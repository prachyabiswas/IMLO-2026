"""Zero-shot scorers for frozen genomic language models.

Two interfaces:
  * causal  -> seq_logprob(seqs)              : total log p(seq), one float per seq
  * masked  -> masked_logprobs(seqs, pos)     : log p(base | context) over A,C,G,T
                                                 at one masked position per seq

Models (Hugging Face Hub; weights are downloaded at run time, never shipped):
  hyena        LongSafari/hyenadna-small-32k-seqlen-hf                     (causal)
  caduceus_ph  kuleshov-group/caduceus-ph_seqlen-131k_d_model-256_n_layer-16 (masked)
  caduceus_ps  kuleshov-group/caduceus-ps_seqlen-131k_d_model-256_n_layer-16 (masked, RC-equivariant)

`CompositionMockScorer` is a synthetic stand-in used only by the unit tests: it
scores sequences purely by GC content, i.e. a pure "composition shortcut".
"""
from __future__ import annotations

import numpy as np

MODELS = {
    "hyena": ("LongSafari/hyenadna-small-32k-seqlen-hf", "causal"),
    "caduceus_ph": ("kuleshov-group/caduceus-ph_seqlen-131k_d_model-256_n_layer-16", "masked"),
    "caduceus_ps": ("kuleshov-group/caduceus-ps_seqlen-131k_d_model-256_n_layer-16", "masked"),
    "nt500": ("InstaDeepAI/nucleotide-transformer-v2-500m-multi-species", "masked_kmer"),
}
BASES = "ACGT"

# Half-width of the window the shuffle must leave untouched around a variant.
# Two is enough for a single-nucleotide tokeniser: it keeps every k-let up to
# k = 3 that touches the variant. A k-mer tokeniser needs the whole token
# containing the variant, which spans at most k-1 bases either side.
DEFAULT_HALF_WIDTH = 2


class _HF:
    required_half_width = DEFAULT_HALF_WIDTH
    rc_equivariant = False

    def __init__(self, name: str, device: str = "cuda", batch_size: int = 64,
                 fp16: bool = False, single_nt: bool = True):
        import torch
        from transformers import AutoTokenizer
        self.torch = torch
        self.repo, self.kind = MODELS[name]
        self.device = device
        self.bs = batch_size
        self.dtype = torch.float16 if fp16 else torch.float32
        self.tok = AutoTokenizer.from_pretrained(self.repo, trust_remote_code=True)
        if single_nt:
            ids = self._ids(["ACGTACGT"])[0]
            assert len(ids) == 8, f"tokenizer is not single-nucleotide: {ids}"
            self.base_ids = [self._ids([b])[0][0] for b in BASES]
            assert len(set(self.base_ids)) == 4

    def _ids(self, seqs):
        cache: dict[str, list[int]] = {}
        return [
            cache[s] if s in cache else cache.setdefault(
                s, self.tok(s, add_special_tokens=False)["input_ids"]
            )
            for s in seqs
        ]

    def _batch(self, seqs):
        return self.torch.tensor(self._ids(seqs), device=self.device)


class CausalScorer(_HF):
    kind = "causal"

    def __init__(self, name="hyena", **kw):
        super().__init__(name, **kw)
        from transformers import AutoModelForCausalLM
        self.model = AutoModelForCausalLM.from_pretrained(
            self.repo, trust_remote_code=True, torch_dtype=self.dtype).to(self.device).eval()

    def seq_logprob(self, seqs: list[str]) -> np.ndarray:
        torch = self.torch
        out = []
        with torch.inference_mode():
            for k in range(0, len(seqs), self.bs):
                x = self._batch(seqs[k:k + self.bs])
                lp = torch.log_softmax(self.model(input_ids=x).logits.float(), -1)
                tok_lp = lp[:, :-1].gather(-1, x[:, 1:, None]).squeeze(-1)
                out.append(tok_lp.sum(1).cpu().numpy())
        return np.concatenate(out)


def load_masked_lm(repo: str, dtype):
    """Load a masked LM from the Hub, tolerating one known incompatibility.

    Caduceus ships its modeling code with the checkpoint, written against a
    transformers whose `tie_weights()` took no arguments. Newer transformers
    calls `tie_weights(recompute_mapping=...)`, so loading raises

        TypeError: CaduceusForMaskedLM.tie_weights() got an unexpected
        keyword argument 'recompute_mapping'

    Pinning transformers down to match would risk the other models, so the
    narrower fix is taken: resolve the class, and only if its `tie_weights`
    really cannot accept the argument, wrap it to swallow extras. If the
    checkpoint is ever updated the signature check makes this a no-op.
    """
    import inspect
    from transformers import AutoConfig, AutoModelForMaskedLM
    try:
        return AutoModelForMaskedLM.from_pretrained(
            repo, trust_remote_code=True, torch_dtype=dtype)
    except TypeError as e:
        if "tie_weights" not in str(e):
            raise
    from transformers.dynamic_module_utils import get_class_from_dynamic_module
    cfg = AutoConfig.from_pretrained(repo, trust_remote_code=True)
    cls = get_class_from_dynamic_module(cfg.auto_map["AutoModelForMaskedLM"], repo)
    sig = inspect.signature(cls.tie_weights)
    takes_kwargs = any(p.kind is inspect.Parameter.VAR_KEYWORD
                       for p in sig.parameters.values())
    if "recompute_mapping" not in sig.parameters and not takes_kwargs:
        old = cls.tie_weights
        cls.tie_weights = lambda self, *a, **kw: old(self)
    return cls.from_pretrained(repo, trust_remote_code=True, torch_dtype=dtype)


class MaskedScorer(_HF):
    kind = "masked"

    def __init__(self, name="caduceus_ph", **kw):
        super().__init__(name, **kw)
        self.rc_equivariant = (name == "caduceus_ps")
        self.model = load_masked_lm(self.repo, self.dtype).to(self.device).eval()
        self.mask_id = self.tok.mask_token_id
        assert self.mask_id is not None

    def masked_logprobs(self, seqs: list[str], pos: list[int]) -> np.ndarray:
        torch = self.torch
        out = []
        bidx = torch.tensor(self.base_ids, device=self.device)
        with torch.inference_mode():
            for k in range(0, len(seqs), self.bs):
                x = self._batch(seqs[k:k + self.bs])
                p = torch.tensor(pos[k:k + self.bs], device=self.device)
                ar = torch.arange(len(p), device=self.device)
                x[ar, p] = self.mask_id
                logits = self.model(input_ids=x).logits.float()[ar, p]
                # renormalise over the four nucleotides only
                out.append(torch.log_softmax(logits[:, bidx], -1).cpu().numpy())
        return np.concatenate(out)


class KmerMaskedScorer(_HF):
    """Masked scorer for a model whose tokeniser groups K_TOK bases into one
    token. Nucleotide Transformer splits a sequence into non-overlapping
    6-mers from the left, with any trailing bases kept as single-nucleotide
    tokens.

    A single substitution changes exactly one token, so the masked marginal is
    taken over the four tokens that differ only at the variant's offset inside
    that token. The score is therefore the token-level log-likelihood ratio,
    renormalised over those four candidates -- the direct analogue of the
    four-base renormalisation used for a single-nucleotide tokeniser.

    Because the token spans up to K_TOK-1 bases either side of the variant, the
    shuffle must hold that whole token fixed; `required_half_width` says so and
    `element_deltas` reads it.
    """
    kind = "masked"
    K_TOK = 6
    required_half_width = K_TOK - 1

    def __init__(self, name="nt500", **kw):
        super().__init__(name, single_nt=False, **kw)
        self.model = load_masked_lm(self.repo, self.dtype).to(self.device).eval()
        self.mask_id = self.tok.mask_token_id
        self.cls_id = self.tok.cls_token_id
        self.pad_id = self.tok.pad_token_id if self.tok.pad_token_id is not None else 0
        assert self.mask_id is not None, "tokeniser has no mask token"
        probe = self.tok.convert_tokens_to_ids([b * self.K_TOK for b in BASES])
        assert len(set(probe)) == 4 and self.tok.unk_token_id not in probe, (
            f"tokeniser does not carry {self.K_TOK}-mer tokens: {probe}")

    def _kmers(self, s: str) -> list[str]:
        k = self.K_TOK
        nfull = len(s) - len(s) % k
        return [s[j:j + k] for j in range(0, nfull, k)] + list(s[nfull:])

    def _locate(self, L: int, p: int) -> tuple[int, int]:
        """(token index, offset of p inside that token)."""
        k = self.K_TOK
        nfull = L - L % k
        return (p // k, p % k) if p < nfull else (nfull // k + (p - nfull), 0)

    def masked_logprobs(self, seqs: list[str], pos: list[int]) -> np.ndarray:
        torch = self.torch
        out = []
        with torch.inference_mode():
            for k0 in range(0, len(seqs), self.bs):
                chunk, ps = seqs[k0:k0 + self.bs], pos[k0:k0 + self.bs]
                rows, tgt, cand = [], [], []
                for s, p in zip(chunk, ps):
                    toks = self._kmers(s)
                    idx, off = self._locate(len(s), p)
                    ids = self.tok.convert_tokens_to_ids(toks)
                    if self.cls_id is not None:
                        ids, idx = [self.cls_id] + ids, idx + 1
                    t = toks[idx - 1] if self.cls_id is not None else toks[idx]
                    rows.append(ids)
                    tgt.append(idx)
                    cand.append(self.tok.convert_tokens_to_ids(
                        [t[:off] + b + t[off + 1:] for b in BASES]))
                n = max(len(r) for r in rows)
                x = torch.full((len(rows), n), self.pad_id, dtype=torch.long, device=self.device)
                am = torch.zeros((len(rows), n), dtype=torch.long, device=self.device)
                for j, r in enumerate(rows):
                    x[j, :len(r)] = torch.tensor(r, device=self.device)
                    am[j, :len(r)] = 1
                p_idx = torch.tensor(tgt, device=self.device)
                ar = torch.arange(len(rows), device=self.device)
                x[ar, p_idx] = self.mask_id
                logits = self.model(input_ids=x, attention_mask=am).logits.float()[ar, p_idx]
                c = torch.tensor(cand, device=self.device)
                out.append(torch.log_softmax(logits.gather(-1, c), -1).cpu().numpy())
        return np.concatenate(out)


def load_scorer(name: str, **kw):
    kind = MODELS[name][1]
    if kind == "causal":
        return CausalScorer(name, **kw)
    if kind == "masked_kmer":
        return KmerMaskedScorer(name, **kw)
    return MaskedScorer(name, **kw)


class CompositionMockScorer:
    """Synthetic causal 'model' whose log-likelihood is a pure function of GC
    content (no positional information at all). For tests only."""
    kind = "causal"

    def __init__(self, gc_weight: float = 1.0, noise: float = 0.0, seed: int = 0):
        self.w, self.noise = gc_weight, noise
        self.rng = np.random.default_rng(seed)

    def seq_logprob(self, seqs):
        gc = np.array([s.count("G") + s.count("C") for s in seqs], float)
        return -self.w * gc + self.noise * self.rng.standard_normal(len(seqs))
