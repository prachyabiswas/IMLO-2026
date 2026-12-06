# Works Cited — where to get each one

Thirteen sources, in the order they appear in the paper's Works Cited. Every link below was
re-checked on 6 December 2026 by actually fetching each one. **All thirteen are free to read.**
Four links in the earlier version of this file no longer worked and have been replaced; the
dead ones are kept below each entry so nobody retries them.

Where a paper has both a preprint and a journal version, **cite the journal version**. Three
of these have different titles in the two places, which is the easiest citation error to make
and the easiest for a reviewer to catch.

---

### 1. Altschul and Erickson 1985 — the k-let shuffle

*Significance of Nucleotide Sequence Alignments: A Method for Random Sequence Permutation That
Preserves Dinucleotide and Codon Usage.* Molecular Biology and Evolution 2(6):526–38.

- PDF: https://scispace.com/pdf/significance-of-nucleotide-sequence-alignments-a-method-for-2k57r47jf9.pdf
  — 13 pages, verified. typeset.io now redirects here; the domain was renamed.
- Oxford version is paywalled.

Why it matters: the Euler-walk shuffle we use, and the admission that nothing about our
shuffle machinery is new. They already did the trinucleotide case in 1985.

### 1b. Cheng and Zhang 2026 — the audit that motivated this

*The Mechanistic Invariance Test: Genomic Language Models Fail to Learn Positional Regulatory
Logic.* arXiv:2604.06549.

- PDF: https://arxiv.org/pdf/2604.06549
- Authors verified on the PDF itself: **Bryan Cheng** and **Jasper Zhang** (equal contribution).
  An earlier draft of our Works Cited expanded the initials "B." and "J." into invented first
  names. Never expand an initial you have not seen written out.

Why it matters: it found gLM likelihoods tracking AT/GC content, on bacterial promoters and
synthetic sequences, and proposed no correction. Our work is the human non-coding case with a
correction attached.

### 2. Benegas, Batra and Song 2023 — GPN, where the idea starts

*DNA Language Models Are Powerful Predictors of Genome-Wide Variant Effects.* PNAS
120(44):e2311219120.

- Free full text: https://pmc.ncbi.nlm.nih.gov/articles/PMC10622914
- DOI: 10.1073/pnas.2311219120

Why it matters: this is where zero-shot variant scoring from a DNA language model was
proposed. We argue against the approach, so the paper that proposed it has to be cited.

### 3. Benegas et al. 2025 — GPN-MSA, and the concession we lean on

*A DNA Language Model Based on Multispecies Alignment Predicts the Effects of Genome-Wide
Variants.* Nature Biotechnology 43(12):1960–65.

- PDF: https://www.zoology.ubc.ca/~otto/veg/Readings/Benegas2025.pdf
- Preprint: https://www.biorxiv.org/content/10.1101/2023.10.10.561776.full.pdf
- DOI: 10.1038/s41587-024-02511-w

**Title trap.** The bioRxiv title is *"GPN-MSA: an alignment-based DNA language model for
genome-wide variant effect prediction"*. That is **not** the Nature Biotechnology title. Use
the published one.

Why it matters: the strongest single sentence supporting our conclusion, and it is theirs,
not ours — previous attempts at unsupervised variant effect prediction with human DNA
language models have underperformed simpler conservation scores.

### 4. Benjamini and Hochberg 1995 — the FDR correction

*Controlling the False Discovery Rate: A Practical and Powerful Approach to Multiple Testing.*
Journal of the Royal Statistical Society: Series B 57(1):289–300.

- PDF: https://www.dcscience.net/Benjamini-Hochberg-1995-FDR.pdf — verified, the full paper,
  masthead reads J. R. Statist. Soc. B (1995) 57, No. 1, pp. 289-300.
- Wiley and JSTOR are paywalled. An earlier version of this file said there was no free copy.
  That was wrong.
- DOI: 10.1111/j.2517-6161.1995.tb02031.x

Why it matters: the procedure that removed both of our nominally significant results. It is
the single most consequential method in the paper after the decomposition itself.

### 5. Dalla-Torre et al. 2025 — Nucleotide Transformer

*Nucleotide Transformer: Building and Evaluating Robust Foundation Models for Human Genomics.*
Nature Methods 22(2):287–97.

- PDF: https://people.stat.sc.edu/hoyen/STAT718/Papers/Nucleotide_Transformer.pdf
- Preprint: https://www.biorxiv.org/content/10.1101/2023.01.11.523679.full.pdf
- DOI: 10.1038/s41592-024-02523-z

Why it matters: the scaled version of the idea — up to 2.5 billion parameters, 3,202 human
genomes — which makes the failure harder to blame on model size.

### 6. Gribskov, McLachlan and Eisenberg 1987 — log-odds scoring

*Profile Analysis: Detection of Distantly Related Proteins.* PNAS 84(13):4355–58.

- Free full text: https://pmc.ncbi.nlm.nih.gov/articles/PMC305087
- DOI: 10.1073/pnas.84.13.4355

Why it matters: our calibrated score is a log-odds against a background, which is the standard
form of a biological sequence score. Cited to show the construction is familiar, not invented.

### 7. Karlin and Altschul 1990 — significance of sequence scores

*Methods for Assessing the Statistical Significance of Molecular Sequence Features by Using
General Scoring Schemes.* PNAS 87(6):2264–68.

- Free full text: https://pmc.ncbi.nlm.nih.gov/articles/PMC53667
- DOI: 10.1073/pnas.87.6.2264

Why it matters: the theory behind BLAST E-values, the other half of the log-odds point.

### 8. Kircher et al. 2019 — our data

*Saturation Mutagenesis of Twenty Disease-Associated Regulatory Elements at Single Base-Pair
Resolution.* Nature Communications 10:3583.

- PDF: https://www.nature.com/articles/s41467-019-11526-w.pdf — Nature Communications is open
  access, so the publisher's own PDF is the one to use.
- Free full text: https://pmc.ncbi.nlm.nih.gov/articles/PMC6687891
- ~~https://krishna.gs.washington.edu/...~~ **dead**, redirects to shendurelab.github.io.
- DOI: 10.1038/s41467-019-11526-w

Why it matters: every measurement in the paper comes from here. Read at least the methods
section; the definition of a functional variant is theirs, not ours.

### 9. Nguyen et al. 2023 — HyenaDNA

*HyenaDNA: Long-Range Genomic Sequence Modeling at Single Nucleotide Resolution.* Advances in
Neural Information Processing Systems 36.

- Proceedings PDF: https://proceedings.neurips.cc/paper_files/paper/2023/file/86ab6927ee4ae9bde4247793c46797c7-Paper-Conference.pdf
- arXiv: https://arxiv.org/abs/2306.15794

Why it matters: one of our two models. NeurIPS 2023 spotlight.

### 10. Patel et al. 2024 — DART-Eval

*DART-Eval: A Comprehensive DNA Language Model Evaluation Benchmark on Regulatory DNA.*
Advances in Neural Information Processing Systems 37, Datasets and Benchmarks Track.

- arXiv PDF: https://arxiv.org/pdf/2412.05430
- Free full text: https://www.ncbi.nlm.nih.gov/pmc/articles/PMC12340898/
- Proceedings: https://proceedings.neurips.cc/paper_files/paper/2024/hash/71998bfc3217ffe1cca1ee084dfadadd-Abstract.html

Why it matters twice over. It is the nearest precedent for our method — they compare model
likelihoods against dinucleotide-shuffled controls — and an independent arrival at our
conclusion: inconsistent performance, no compelling gain over simpler baselines, much higher
compute cost.

### 11. Schiff et al. 2024 — Caduceus

*Caduceus: Bi-Directional Equivariant Long-Range DNA Sequence Modeling.* Proceedings of the
41st International Conference on Machine Learning, PMLR 235:43632–48.

- arXiv PDF: https://arxiv.org/pdf/2403.03234
- Proceedings: https://proceedings.mlr.press/v235/schiff24a.html

Why it matters: our second model, and the source of the reverse-complement equivariance that
gives us the one control that passes exactly.

### 12. Tang et al. 2025 — the failure, independently found

*Evaluating the Representational Power of Pre-Trained DNA Language Models for Regulatory
Genomics.* Genome Biology 26:203.

- PDF: https://link.springer.com/content/pdf/10.1186/s13059-025-03674-8.pdf — Genome Biology is
  fully open access.
- Journal: https://link.springer.com/article/10.1186/s13059-025-03674-8
- ~~https://repository.cshl.edu/41903/...~~ did not load on 6 December; use Springer.
- DOI: 10.1186/s13059-025-03674-8

Why it matters: our AUROC of 0.495 is an independent replication of their finding. They also
showed a CLS-token probe barely beats bag-of-dinucleotide frequencies, which gestures at
composition without measuring it. That gap is what our paper fills.

### 13. Tomaz da Silva et al. 2025 — the closest prior work

*Nucleotide Dependency Analysis of Genomic Language Models Detects Functional Elements.*
Nature Genetics 57(10):2589–602.

- PDF: https://pmc.ncbi.nlm.nih.gov/articles/PMC12513839/pdf/ — serves 41588_2025_Article_2347.pdf,
  and the title on page one confirms the **journal** version, not the preprint.
- Free full text: https://www.ncbi.nlm.nih.gov/pmc/articles/PMC12513839/
- Also: https://push-zb.helmholtz-munich.de/deliver.php?id=42996 (downloads without a filename)
- Preprint: https://www.biorxiv.org/content/10.1101/2024.07.27.605418.full.pdf
- DOI: 10.1038/s41588-025-02347-3

**Title trap.** The bioRxiv title is *"Nucleotide dependency analysis of DNA language models
reveals genomic functional elements"*. The journal title says **genomic** language models and
**detects**. Use the published one.

**Read this one properly.** It is the biggest risk to our novelty claim: same dataset, same
post-hoc slot, and their score beats the one we decompose. The paper names them in the
introduction and states plainly that we neither compete with nor beat them. Make sure the
rewrite keeps that.

---

## If you add more

Two rules, both learned the hard way on this list:

0. **Open the link before you trust it.** Four of these thirteen were stale when re-checked
   in December 2026, after having been checked once already. A citation whose link 404s is
   still a valid citation, but a reader who cannot reach it will assume the worst.
1. **Take the title from the published version, not the preprint.** Three of the thirteen
   differ. A title that does not match its own citation is the first thing a reader checks.
2. **Do not cite anything nobody on the team has opened.** A citation is a claim that you read
   it. If it is in the list only because it sounded relevant, take it out.
