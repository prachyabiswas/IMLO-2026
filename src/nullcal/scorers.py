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
}
BASES = "ACGT"


class _HF:
    def __init__(self, name: str, device: str = "cuda", batch_size: int = 64, fp16: bool = False):
        import torch
        from transformers import AutoTokenizer
        self.torch = torch
        self.repo, self.kind = MODELS[name]
        self.device = device
        self.bs = batch_size
        self.dtype = torch.float16 if fp16 else torch.float32
        self.tok = AutoTokenizer.from_pretrained(self.repo, trust_remote_code=True)
        ids = self._ids(["ACGTACGT"])[0]
        assert len(ids) == 8, f"tokenizer is not single-nucleotide: {ids}"
        self.base_ids = [self._ids([b])[0][0] for b in BASES]
        assert len(set(self.base_ids)) == 4

    def _ids(self, seqs):
        return [self.tok(s, add_special_tokens=False)["input_ids"] for s in seqs]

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


class MaskedScorer(_HF):
    kind = "masked"

    def __init__(self, name="caduceus_ph", **kw):
        super().__init__(name, **kw)
        from transformers import AutoModelForMaskedLM
        self.model = AutoModelForMaskedLM.from_pretrained(
            self.repo, trust_remote_code=True, torch_dtype=self.dtype).to(self.device).eval()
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


def load_scorer(name: str, **kw):
    kind = MODELS[name][1]
    return CausalScorer(name, **kw) if kind == "causal" else MaskedScorer(name, **kw)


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
