const fs = require("fs");
const {
  Document, Packer, Paragraph, TextRun, HeadingLevel, AlignmentType,
  Table, TableRow, TableCell, WidthType, ShadingType, BorderStyle,
  Header, PageNumber, TabStopType, PageOrientation, ImageRun,
} = require("docx");

// ---- MLA page setup -------------------------------------------------------
// 12 pt Times New Roman, double spaced, 1 inch margins, US Letter.
const PT12 = 24;          // half-points
const DOUBLE = 480;       // 240 = single
const INCH = 1440;        // twips
const CONTENT = 12240 - 2 * INCH;   // 9360 usable width

const FONT = "Times New Roman";

// Body paragraph: double spaced, half-inch first-line indent, no space between.
const body = (text, opts = {}) =>
  new Paragraph({
    spacing: { line: DOUBLE, before: 0, after: 0 },
    indent: opts.noIndent ? undefined : { firstLine: 720 },
    alignment: opts.align || AlignmentType.LEFT,
    children: parseRuns(text),
  });

// Lets us write *italic* and **bold** inline without hand-building runs.
function parseRuns(text) {
  const out = [];
  const re = /(\*\*[^*]+\*\*|\*[^*]+\*)/g;
  let last = 0, m;
  while ((m = re.exec(text)) !== null) {
    if (m.index > last) out.push(new TextRun({ text: text.slice(last, m.index), font: FONT, size: PT12 }));
    const tok = m[0];
    if (tok.startsWith("**")) out.push(new TextRun({ text: tok.slice(2, -2), font: FONT, size: PT12, bold: true }));
    else out.push(new TextRun({ text: tok.slice(1, -1), font: FONT, size: PT12, italics: true }));
    last = m.index + tok.length;
  }
  if (last < text.length) out.push(new TextRun({ text: text.slice(last), font: FONT, size: PT12 }));
  return out.length ? out : [new TextRun({ text: "", font: FONT, size: PT12 })];
}

// Section heading. MLA has no prescribed heading style; left, bold, double spaced.
const h = (text) =>
  new Paragraph({
    spacing: { line: DOUBLE, before: 0, after: 0 },
    keepNext: true,
    children: [new TextRun({ text, font: FONT, size: PT12, bold: true })],
  });

const sub = (text) =>
  new Paragraph({
    spacing: { line: DOUBLE, before: 0, after: 0 },
    keepNext: true,
    children: [new TextRun({ text, font: FONT, size: PT12, italics: true })],
  });

// Display formula: centred, single-spaced so it does not eat the page budget.
const formula = (text) =>
  new Paragraph({
    spacing: { line: DOUBLE, before: 0, after: 0 },
    alignment: AlignmentType.CENTER,
    children: [new TextRun({ text, font: FONT, size: PT12, italics: true })],
  });

// Works Cited entry: hanging indent, double spaced.
const cite = (text) =>
  new Paragraph({
    spacing: { line: DOUBLE, before: 0, after: 0 },
    indent: { left: 720, hanging: 720 },
    children: parseRuns(text),
  });

// ---- tables ---------------------------------------------------------------
function tcell(text, { bold = false, width, align = AlignmentType.LEFT, shade = false } = {}) {
  return new TableCell({
    width: { size: width, type: WidthType.DXA },
    shading: shade ? { type: ShadingType.CLEAR, fill: "EEEEEE" } : undefined,
    margins: { top: 40, bottom: 40, left: 90, right: 90 },
    children: [
      new Paragraph({
        spacing: { line: 240, before: 20, after: 20 },
        alignment: align,
        children: [new TextRun({ text, font: FONT, size: 20, bold })],
      }),
    ],
  });
}

function makeTable(widths, rows) {
  return new Table({
    columnWidths: widths,
    width: { size: widths.reduce((a, b) => a + b, 0), type: WidthType.DXA },
    rows: rows.map(
      (r, i) =>
        new TableRow({
          tableHeader: i === 0,
          children: r.map((c, j) =>
            tcell(c, {
              bold: i === 0,
              width: widths[j],
              shade: i === 0,
              align: j === 0 ? AlignmentType.LEFT : AlignmentType.CENTER,
            })
          ),
        })
    ),
  });
}

const figure = (file, wPx, hPx) =>
  new Paragraph({
    spacing: { line: 240, lineRule: "auto", before: 120, after: 60 },
    alignment: AlignmentType.CENTER,
    children: [
      new ImageRun({
        type: "png",
        data: fs.readFileSync(file.startsWith("/") ? file : "/home/claude/imlo-2026/figures/" + file),
        transformation: { width: wPx, height: hPx },
      }),
    ],
  });

const caption = (text) =>
  new Paragraph({
    spacing: { line: DOUBLE, before: 0, after: 0 },
    children: parseRuns(text),
  });

// ---- content --------------------------------------------------------------
const W3 = [4200, 2580, 2580];
const W4 = [3000, 2120, 2120, 2120];
const W5 = [2600, 1690, 1690, 1690, 1690];

const children = [];

// First page block: names, school, date, top left.
[
  "Apurbo Kumar, Bangladesh University of Engineering and Technology",
  "Prachya Biswas, BRAC University",
  "Siddhartha Hrishit Chakraborty, Bangladesh University of Engineering and Technology",
  "International Machine Learning Olympiad, Fall 2026",
  "6 December 2026",
].forEach((line) =>
  children.push(
    new Paragraph({
      spacing: { line: DOUBLE, before: 0, after: 0 },
      children: [new TextRun({ text: line, font: FONT, size: PT12 })],
    })
  )
);

children.push(
  new Paragraph({
    spacing: { line: DOUBLE, before: 0, after: 0 },
    alignment: AlignmentType.CENTER,
    children: [
      new TextRun({
        text: "What a Genomic Language Model's Variant Score Is Made Of",
        font: FONT,
        size: PT12,
      }),
    ],
  })
);

// ---------------- 1. The problem ----------------
children.push(h("The Problem"));

children.push(body(
  "Most of the human genome does not code for protein, and a large share of the variants that " +
  "genome-wide association studies link to disease fall in the stretches that control when genes " +
  "switch on. Deciding which of those variants actually changes anything is slow. The measurement " +
  "of record, a massively parallel reporter assay, takes weeks of laboratory work for a single " +
  "element, and it has been run on only a handful of them."
));

children.push(body(
  "Genomic language models promise to skip the assay. Trained only to predict masked or next bases " +
  "across the genome, they assign any sequence a likelihood, so a variant can be scored by how much " +
  "it changes that likelihood. No labels, no experiment, and in principle any variant in the genome. " +
  "The appeal is obvious, and the approach has been proposed repeatedly."
));

children.push(body(
  "The promise has not held. Tang et al. evaluated zero-shot genomic language models against " +
  "saturation-mutagenesis measurements and found correlations near zero. We replicate that result " +
  "and extend it from four elements to twenty-one: across 29,404 single-nucleotide variants, " +
  "HyenaDNA reaches a median per-element AUROC of 0.495 and Caduceus-PS 0.492, where chance is 0.500. " +
  "On the same elements, using one replicate measurement to predict another reaches 0.958. The task " +
  "is learnable; these scores are not learning it."
));

children.push(body(
  "The approach has a lineage. Benegas et al. proposed scoring variants from an unsupervised DNA " +
  "language model and showed it worked in *Arabidopsis*; Dalla-Torre et al. scaled it to 2.5 " +
  "billion parameters. On human non-coding DNA the results have been weaker. Patel et al. " +
  "benchmarked several such models on regulatory DNA and found " +
  "inconsistent performance, no compelling gain over simpler baselines, and much higher compute " +
  "cost. The authors of GPN-MSA concede the point outright: unsupervised variant effect prediction " +
  "with human DNA language models has underperformed simpler conservation scores."
));

children.push(body(
  "Two responses have appeared. Tang et al. show that embeddings from pre-trained models are barely " +
  "better than bag-of-dinucleotide frequencies on regulatory tasks, which gestures at composition " +
  "without measuring it. Tomaz da Silva et al. replace the likelihood score altogether, scoring a variant " +
  "by how strongly the model's prediction at one position depends on another, and recover " +
  "functional elements the reconstruction score misses. Their method is post-hoc and " +
  "model-agnostic as ours is, runs on the same data, and beats the score we decompose. We are not " +
  "competing with it. They build a better score; we open the one it replaces."
));

children.push(body(
  "What nobody has reported is what the score is *made of*. A score near chance can fail in several " +
  "ways, and they call for different responses. If a usable signal is buried under a compositional " +
  "one, removing the composition should recover it. If the signal is largely absent, no amount of " +
  "debiasing will help, and the field should spend its effort elsewhere. Distinguishing these " +
  "requires opening the score rather than benchmarking it again."
));

children.push(body(
  "This report does that. We split a genomic language model's variant score, exactly and without " +
  "fitting anything, into the orders of sequence statistics it depends on, and we report what " +
  "fraction of it is composition."
));

// ---------------- 2. What we tried ----------------
children.push(h("What We Tried"));

children.push(sub("The data"));

children.push(body(
  "Kircher et al. measured every possible single-nucleotide substitution at every position of twenty " +
  "disease-associated regulatory elements. We use the 21 primary elements of that release: 187 to 601 " +
  "base pairs long, GC content from 0.28 to 0.78, 29,404 single-nucleotide variants in total. A variant " +
  "counts as functional when its p-value is below 1e-5 and its absolute effect is at least 0.1, and " +
  "non-functional when its p-value exceeds 0.1. That leaves 4,039 functional and 17,202 non-functional " +
  "variants; the remaining 8,163 fall between the thresholds and are excluded from every AUROC rather " +
  "than being quietly assigned to one side."
));

children.push(body(
  "Four elements were measured twice in independent experiments. Using one replicate to predict the " +
  "other gives a median AUROC of 0.958. This number does more work than any other here: it says the " +
  "task is learnable on this data and that 0.5 is not an inherent limit, which turns \"the models " +
  "score 0.49\" from a disappointing fact into an interpretable one."
));

children.push(body(
  "The same assay also bounds how much of a measured effect is reproducible signal rather than noise. " +
  "One element, the SORT1 enhancer, was cloned in both orientations. Effects measured in the two " +
  "orientations agree at Spearman 0.80 across the 1,781 substitutions present in both, against 0.85 " +
  "between independent replicates of a single orientation (Fig. 1). Orientation costs almost nothing: " +
  "the ceiling is set by assay noise, not by which way round the element was inserted."
));

children.push(figure("figS1_sort1_orientation.png", 290, 302));
children.push(caption(
  "Fig. 1. The assay against itself. Each point is one substitution scored in the forward and in the " +
  "reverse-cloned copy of the SORT1 enhancer; the dotted line is equality. Agreement between " +
  "orientations is close to agreement between replicates, which is what makes the 0.958 replicate " +
  "ceiling a property of the measurement rather than of the construct."
));

children.push(body(
  "Nothing here is trained, so there is no train/test split to report. Every model is frozen and " +
  "evaluated zero-shot on all 21 elements. We say this explicitly because its absence is otherwise " +
  "read as an omission."
));

children.push(sub("The baseline that should not win"));

children.push(body(
  "Before touching a model we scored the variants with features that contain no biology at all: whether " +
  "the substitution changes GC content, whether it creates or destroys a CpG, and Markov models of order " +
  "zero to two. Figure 2 gives the result.", { noIndent: false }
));

children.push(figure("fig4_auroc_overview.png", 420, 245));
children.push(caption(
  "Fig. 2. Every score we computed, against chance and against the measured ceiling. Medians across " +
  "the 21 elements, with element-level bootstrap intervals. The whole field of scores sits inside a " +
  "band of width 0.09 around chance while the ceiling stands at 0.96."
));

children.push(body(
  "A single binary feature beats both models. Knowing only whether a substitution raised or lowered the " +
  "GC content of the element separates functional from non-functional variants better than either " +
  "model's full likelihood. That is the fact the rest of this report explains."
));

children.push(body(
  "The reason is not mysterious. Regulatory elements are GC-rich relative to the genome and " +
  "transcription factor binding sites more so, so a substitution that changes GC is likelier to " +
  "fall inside one. On these elements 20.6 per cent of GC-changing substitutions are functional " +
  "against 16.0 per cent of GC-preserving ones. A model that has learned only that GC-rich DNA is " +
  "statistically unusual inherits that correlation for free, without representing a binding site " +
  "at all. This is why every comparison below is made *within* a GC stratum: pooling rewards any " +
  "score that tracks GC, which is the signal we are trying to remove."
));

children.push(sub("Null calibration"));



children.push(body(
  "To measure how much of a score is composition, compare it against a background holding " +
  "composition fixed. Let S(x) be the model's score for a variant in context x, and let shuffle_k " +
  "preserve the k-let counts of x inside a fixed window around the variant, drawn by the Euler-walk " +
  "construction of Altschul and Erickson. The calibrated score is"
));

children.push(formula("S_null(x) = S(x) − (1/K) Σ S(shuffle_k(x))"));

children.push(body(
  "The condition is worth stating plainly. If the score decomposes as f(k-let counts) + g(x), every " +
  "shuffle carries the same counts and therefore the same f, so subtracting their mean cancels f " +
  "exactly and leaves g. The correction removes a composition shortcut precisely when the shortcut " +
  "is a function of the preserved counts.", { noIndent: false }
));

children.push(figure("fig0_method_schematic.png", 610, 264));
children.push(caption(
  "Fig. 3. The construction end to end. Left: K shuffles preserve the k-let counts of a window of " +
  "half-width w around the variant, and the calibrated score is the gap between the observed score " +
  "and the mean of the shuffles. Right: the three nested levels, expanded in Fig. 4."
));

children.push(body(
  "Because S is a log-probability, the calibrated score can be rewritten as the log-odds of the observed " +
  "sequence against a composition-matched background. That is the same form as a BLOSUM substitution " +
  "score or a BLAST E-value, which is a reason to trust the construction rather than a claim of novelty."
));

children.push(body(
  "Shuffled controls are not new here. Patel et al. compare model likelihoods against " +
  "dinucleotide-shuffled sequences as a sanity check on whole elements. What is new is doing this " +
  "at single-variant resolution, nesting the levels, and reading a share off the result."
));

children.push(sub("The nested decomposition"));

children.push(body(
  "Running the same construction at three levels gives the contribution of each order of statistic. " +
  "Write m1, m2 and m3 for the mean shuffled score at mononucleotide, dinucleotide and trinucleotide " +
  "level. Then for the observed score Δ,"
));

children.push(formula("Δ = m1 + (m2 − m1) + (m3 − m2) + (Δ − m3)"));

children.push(figure("fig1b_nested_identity.png", 370, 330));
children.push(caption(
  "Fig. 4. Why the split is attribution and not arithmetic. The preserving sets nest, so each " +
  "difference is the additional contribution of that order of statistic, and the four parts sum to " +
  "the observed score exactly for every variant with nothing fitted."
));

children.push(body(
  "Every sequence preserving dinucleotide counts also preserves mononucleotide counts, so the " +
  "dinucleotide shuffles are a subset of the mononucleotide ones and m2 − m1 is exactly what the " +
  "model gains from dinucleotide counts on top of base counts (Fig. 4). We call the first three " +
  "parts together the composition share and the last the order share. The identity is enforced in " +
  "code and covered by the test suite."
));

children.push(sub("The window, and why it matters"));

children.push(body(
  "Shuffles are applied inside a window of half-width w around the variant, with w = 2 for " +
  "single-nucleotide tokenisers, which covers every k-let up to k = 3 that touches the variant. This " +
  "choice is load-bearing and we report it as such. Since the order part is Δ − m3, a wider window " +
  "leaves more real context inside the shuffles, m3 moves closer to Δ, and the order share shrinks. " +
  "Any order share we quote is relative to a window, and we measure the dependence rather than assuming " +
  "it away."
));

children.push(sub("What we changed course on"));

children.push(body(
  "We froze ten predictions before running a single model. One of them, P3, was the claim the project " +
  "was built on: that dinucleotide calibration would raise AUROC by at least 0.02 with an interval " +
  "excluding zero. **P3 failed.** The gain was +0.006 on HyenaDNA with an interval from −0.021 to +0.036.", { noIndent: false }
));

children.push(body(
  "The primary claim therefore moved, in writing and after the data that forced it, from \"calibration " +
  "improves variant effect prediction\" to \"composition explains why the score fails\". We report the " +
  "original claim rather than quietly replacing it, because a pre-registration whose failures are hidden " +
  "is worth nothing."
));

children.push(sub("Models"));

children.push(body(
  "We use two models that share no components: HyenaDNA, a causal implicit-convolution model, and " +
  "Caduceus-PS, a masked bidirectional state-space model that is reverse-complement equivariant by " +
  "parameter sharing. Agreement between two such different architectures is a property of the task " +
  "rather than of one model. A third checkpoint, Caduceus-Ph, was excluded: in half precision every " +
  "score was non-finite, and in single precision the scores are finite but degenerate — three " +
  "different corrections identical to sixteen decimal places, the dinucleotide part exactly zero. A " +
  "score invariant to shuffling at every level is not reading the sequence."
));

// ---------------- 3. Results ----------------
children.push(h("Results"));

children.push(sub("What the score is made of"));

children.push(body(
  "Figure 5 gives the decomposition. Pooled over all variants, the raw median shares are 0.346, " +
  "0.305, 0.108 and 0.232 for HyenaDNA and 0.308, 0.306, 0.093 and 0.216 for Caduceus-PS. Because " +
  "these are medians across elements and medians of ratios need not sum to one, they sum to 0.992 " +
  "and 0.923; renormalised, the composition share is 0.766 in both models and the order share 0.234 " +
  "and 0.234. Every share we quote below is the renormalised one."
));



children.push(figure("fig1_decomposition.png", 400, 244));
children.push(caption(
  "Fig. 5. The decomposition. Bars stop short of 1.0 because the shares are medians " +
  "across 21 elements and medians of ratios need not sum to one; the shortfall is shown rather " +
  "than hidden. The order share is labelled inside each bar."
));

children.push(body(
  "About three-quarters of a genomic language model's variant score is k-let composition. Two " +
  "architectures that share no components divide their scores almost identically. We present the " +
  "agreement to three decimal places as a coincidence of rounding rather than as precision; twenty-one " +
  "elements cannot support that.", { noIndent: false }
));

children.push(body(
  "The durable finding is the direction. In both models the order share is *higher* on GC-preserving " +
  "substitutions and *lower* on GC-changing ones. Composition dominates most exactly where a GC shortcut " +
  "is available, which is the direction the mechanism predicts, and two unrelated models show it."
));

children.push(figure("fig2_order_share.png", 360, 246));
children.push(caption(
  "Fig. 6. Order share by GC stratum, renormalised. Both models put more weight on order where no GC " +
  "shortcut is available, 0.282 and 0.259, than where one is, 0.227 and 0.221. Pooled over all " +
  "substitutions the two models agree to three decimal places at 0.234."
));

children.push(sub("Removing the composition does not recover the task"));

children.push(body(
  "If the models held a usable signal underneath a compositional one, calibration should surface it. " +
  "Across both models and all strata the largest improvement in median AUROC is 0.026, against a " +
  "ceiling of 0.958. Two comparisons had bootstrap intervals excluding zero. Element by element the " +
  "picture is not a shift but a scatter (Fig. 7)."
));

children.push(figure("fig3_paired_auroc.png", 420, 256));
children.push(caption(
  "Fig. 7. Per-element AUROC before and after calibration, one line per element. Calibration moves " +
  "elements in both directions by comparable amounts in both models. The median shift reported in " +
  "Table 1 is the small residue of that scatter, not a consistent gain."
));

children.push(
  makeTable(W5, [
    ["Comparison", "AUROC", "\u0394 vs raw", "p", "q (FDR)"],
    ["HyenaDNA, all, tri_null", "0.514", "+0.0231", "0.032", "0.449"],
    ["Caduceus-PS, GC-chg, mono_null", "0.520", "+0.0224", "0.010", "0.152"],
    ["HyenaDNA, GC-pres, tri_null", "0.503", "+0.0262", "0.282", "0.761"],
  ])
);
children.push(caption(
  "Table 1. The three largest gains in the study. The first two are the only bootstrap intervals " +
  "that exclude zero; the third is the largest point estimate and its interval runs from \u22120.043 " +
  "to +0.078."
));

children.push(body(
  "Neither survives correction for multiple testing. We ran six scores across three strata in two " +
  "models, and the bootstrap intervals were never adjusted for that. Under Benjamini-Hochberg " +
  "control the first goes from p = 0.032 to q = 0.449 and the second from p = 0.010 to q = 0.152. " +
  "**No calibrated score reaches q < 0.05 in any stratum in either model.** We report this against " +
  "our own earlier reading of the same numbers.", { noIndent: false }
));

children.push(body(
  "So the share of the *score* that is composition is large, and the share of the *error* that removing " +
  "it accounts for is not. Those are different quantities, and conflating them is the mistake the " +
  "decomposition exposes."
));

children.push(body(
  "The correction is not inert, though, and it is worth separating what it does from what it buys. " +
  "Raw scores are systematically larger in absolute value on GC-changing substitutions than on " +
  "GC-preserving ones: a ratio of 1.17 on HyenaDNA and 1.35 on Caduceus-PS. Calibration brings both " +
  "to within 0.07 of parity (Fig. 8). The composition sensitivity the method targets is measurably " +
  "removed. Task performance simply does not follow it."
));

children.push(figure("figS2_gc_ratio.png", 400, 219));
children.push(caption(
  "Fig. 8. Magnitude inflation on GC-changing substitutions, before and after calibration. A ratio " +
  "of 1.0 is parity between the strata. Most of the inflation is gone in both models, which is the " +
  "method working on real data and not only on the synthetic controls."
));

children.push(sub("A synthetic check, where the answer is known"));

children.push(body(
  "A negative result on real data invites the objection that the method, not the model, is at fault. " +
  "We tested it on 2,210 synthetic sequences where the ground truth is ours to set. An AT titration " +
  "sweeps base composition from 30 to 80 per cent at fixed length, so any score reading composition " +
  "must track it. A motif battery plants TATA, Inr, CCAAT and GC-box consensus sequences against " +
  "scrambled controls of identical composition, so only a score reading order can find them. We ran " +
  "the pipeline first on two reference scorers whose behaviour we fixed by construction, then on the " +
  "real model."
));

children.push(body(
  "On the composition-only scorer, correlation with the AT sweep falls from 0.980 to exactly 0.000: " +
  "calibration removes the signal entirely. On the motif-reading scorer it falls to −0.046 and all " +
  "four planted motifs survive. The method does what it claims — it removes composition and " +
  "preserves order. Applied to HyenaDNA the same pipeline takes the raw correlation from 0.601 to " +
  "0.013 and then recovers **one planted motif of four, reporting a second in the wrong " +
  "direction**. The residual order-dependence is not merely small; on a task built to be easy for " +
  "it, most of it is absent or backwards.", { noIndent: false }
));

children.push(sub("How far the context reaches"));

children.push(body(
  "Sweeping the window half-width from 2 to 40 on three elements, the order share decays " +
  "monotonically — 0.194 to 0.101 for HyenaDNA and 0.200 to 0.087 for Caduceus-PS — while the " +
  "mononucleotide share rises from 0.347 to 0.661. Both models keep some dependence on context beyond " +
  "40 base pairs, and calibrated AUROC stays flat across the sweep. The dependence is real and " +
  "carries almost no variant-effect signal."
));

children.push(sub("What did not work"));

children.push(body(
  "Of ten pre-registered predictions, P3 failed outright, P11 failed on both models, and P1 and P5 " +
  "each passed on one model and failed on the other. P11 is worth naming: we predicted the " +
  "composition share would predict where calibration helps, making it a label-free diagnostic of " +
  "whether a zero-shot score can be trusted on an element. The correlation is +0.014 on HyenaDNA " +
  "and +0.023 on Caduceus-PS against a pre-registered threshold of −0.3. It does not work, and we " +
  "had committed to reporting that before running it."
));

children.push(body(
  "One control passed exactly. Caduceus-PS is reverse-complement equivariant by construction, so " +
  "strand symmetrisation cannot change its score, and it does not: raw and strand-symmetrised values " +
  "agree to every digit, 0.4917547834843907, in all three strata."
));

// ---------------- 4. Deployment ----------------
children.push(h("Deployment"));

children.push(body(
  "The users are clinical genetics pipelines ranking thousands of non-coding variants per patient " +
  "with no assay available, and research groups triaging candidates before committing laboratory " +
  "time. Both want a cheap filter."
));

children.push(sub("Running costs"));

children.push(body(
  "Measured on the Tesla T4 runs behind this report, dinucleotide calibration at K = 32 costs roughly " +
  "3.9 GPU-hours for a 50,000-variant exome triage on HyenaDNA and 10.7 on Caduceus-PS, a few US " +
  "dollars at on-demand rates. A two-stage gate that computes the raw score first and escalates only " +
  "borderline candidates cuts that by about two-thirds. Cost is not the obstacle."
));

children.push(sub("Whether it is worth deploying"));

children.push(body(
  "**It is not.** Neither model's zero-shot likelihood delta should be deployed alone for clinical " +
  "variant classification. Both score below a single GC feature and far below what the assay's own " +
  "replicates achieve, and calibration does not close the gap. A pipeline that already uses these " +
  "scores and will not drop them can recover a little by calibrating and abstaining: at 53 per cent " +
  "coverage, precision on the top tenth of calls rises from 0.100 to 0.203 on Caduceus-PS (Fig. 9). " +
  "That is a real gain, and it is a gain from refusing to answer rather than from answering better.", { noIndent: false }
));

children.push(figure("fig5_risk_coverage.png", 420, 260));
children.push(caption(
  "Fig. 9. Precision of the top tenth of calls against the fraction of variants scored. Calibrated " +
  "scores hold a higher precision than raw ones across the whole coverage range in both models. " +
  "These curves are descriptive and carry no multiple-comparison correction."
));

children.push(sub("Failure modes to check for"));

children.push(body(
  "A degenerate model head, as in Caduceus-Ph, shows as non-finite scores in half precision or as " +
  "different corrections returning identical values in single precision. Causal models are blind at " +
  "the first position on the forward strand. Models without reverse-complement equivariance must be " +
  "averaged over both strands. A wider shuffle window silently shrinks the measured order share, so " +
  "the window must travel with any number derived from it. Each is checkable, and each is silent if " +
  "it is not checked."
));

children.push(sub("What we would tell the field"));

children.push(body(
  "The failure here is not a contamination problem waiting for a better debiasing step. " +
  "Three-quarters of the score is composition, removing it recovers almost nothing, and a controlled " +
  "check shows the remaining order-dependence finding one planted motif in four. Effort is better " +
  "spent on supervised models or on alignment- and conservation-based signals, which clear this bar " +
  "by a wide margin and which the gLM literature itself now concedes are stronger here. That is a " +
  "narrower conclusion than we set out to reach, and it is the one the data supports."
));

// ---------------- Works Cited ----------------
children.push(h("Works Cited"));

[
  "Altschul, Stephen F., and Bruce W. Erickson. \"Significance of Nucleotide Sequence Alignments: A Method for Random Sequence Permutation That Preserves Dinucleotide and Codon Usage.\" *Molecular Biology and Evolution*, vol. 2, no. 6, 1985, pp. 526–38.",
  "Benegas, Gonzalo, Sanjit Singh Batra, and Yun S. Song. \"DNA Language Models Are Powerful Predictors of Genome-Wide Variant Effects.\" *Proceedings of the National Academy of Sciences*, vol. 120, no. 44, 2023, article e2311219120, doi:10.1073/pnas.2311219120.",
  "Benegas, Gonzalo, et al. \"A DNA Language Model Based on Multispecies Alignment Predicts the Effects of Genome-Wide Variants.\" *Nature Biotechnology*, vol. 43, no. 12, 2025, pp. 1960–65, doi:10.1038/s41587-024-02511-w.",
  "Benjamini, Yoav, and Yosef Hochberg. \"Controlling the False Discovery Rate: A Practical and Powerful Approach to Multiple Testing.\" *Journal of the Royal Statistical Society: Series B*, vol. 57, no. 1, 1995, pp. 289–300.",
  "Dalla-Torre, Hugo, et al. \"Nucleotide Transformer: Building and Evaluating Robust Foundation Models for Human Genomics.\" *Nature Methods*, vol. 22, no. 2, 2025, pp. 287–97, doi:10.1038/s41592-024-02523-z.",
  "Gribskov, Michael, Andrew D. McLachlan, and David Eisenberg. \"Profile Analysis: Detection of Distantly Related Proteins.\" *Proceedings of the National Academy of Sciences*, vol. 84, no. 13, 1987, pp. 4355–58.",
  "Karlin, Samuel, and Stephen F. Altschul. \"Methods for Assessing the Statistical Significance of Molecular Sequence Features by Using General Scoring Schemes.\" *Proceedings of the National Academy of Sciences*, vol. 87, no. 6, 1990, pp. 2264–68.",
  "Kircher, Martin, et al. \"Saturation Mutagenesis of Twenty Disease-Associated Regulatory Elements at Single Base-Pair Resolution.\" *Nature Communications*, vol. 10, no. 1, 2019, article 3583, doi:10.1038/s41467-019-11526-w.",
  "Nguyen, Eric, et al. \"HyenaDNA: Long-Range Genomic Sequence Modeling at Single Nucleotide Resolution.\" *Advances in Neural Information Processing Systems*, vol. 36, 2023, pp. 43177–201.",
  "Patel, Aman, et al. \"DART-Eval: A Comprehensive DNA Language Model Evaluation Benchmark on Regulatory DNA.\" *Advances in Neural Information Processing Systems 37: Datasets and Benchmarks Track*, 2024.",
  "Schiff, Yair, et al. \"Caduceus: Bi-Directional Equivariant Long-Range DNA Sequence Modeling.\" *Proceedings of the 41st International Conference on Machine Learning*, vol. 235, PMLR, 2024, pp. 43632–48.",
  "Tang, Ziqi, Nirali Somia, Yiyang Yu, and Peter K. Koo. \"Evaluating the Representational Power of Pre-Trained DNA Language Models for Regulatory Genomics.\" *Genome Biology*, vol. 26, no. 1, 2025, article 203, doi:10.1186/s13059-025-03674-8.",
  "Tomaz da Silva, Pedro, et al. \"Nucleotide Dependency Analysis of Genomic Language Models Detects Functional Elements.\" *Nature Genetics*, vol. 57, no. 10, 2025, pp. 2589–602, doi:10.1038/s41588-025-02347-3.",
].forEach((c) => children.push(cite(c)));

// ---------------- AI use note ----------------
children.push(h("Note on the Use of AI"));

children.push(body(
  "We used an AI assistant (Claude) during this project for literature search, for drafting and " +
  "debugging analysis code, for discussing the design of the decomposition and the controls, and for " +
  "producing a structured outline of this report. Every experiment was specified, run and checked by " +
  "the authors, and every number in this report traces to a committed artifact in the project " +
  "repository. All prose in this report was written by the authors."
));

// ---- document -------------------------------------------------------------
const doc = new Document({
  styles: {
    default: {
      document: { run: { font: FONT, size: PT12 } },
    },
  },
  sections: [
    {
      properties: {
        page: {
          size: { width: 12240, height: 15840 },
          margin: { top: INCH, right: INCH, bottom: INCH, left: INCH },
        },
      },
      children,
    },
  ],
});

Packer.toBuffer(doc).then((buf) => {
  fs.writeFileSync("/home/claude/paper/NullCal-gLM-IMLO-2026.docx", buf);
  console.log("wrote NullCal-gLM-IMLO-2026.docx");
});
