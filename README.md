# PC-90322 | GHZ to W: optimal fidelity at high output rates and a communication converse

[Problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/2936) · [Paper](proof.pdf) · [Proof and references](submission/proof.md) · [Checks](check_output.txt) · [Work log](log.md)

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal contributions (50% each) for supervision and computational resources. OpenAI Codex (gpt-6.3-astra xhigh) assisted with research, proof, code, checks and writing.

**Partial solution.** We study squared fidelity of the entire trace-preserving output. For n input GHZ and m target W states, the optimum is asymptotic to $2^n(4/9)^m$ if the limsup of n/m is below H = 0.9182958341. At equality the exponent still matches. With no messages from Charlie, we give the full exponent with switches at H and J = 0.9919451342 and an exact finite optimum for n ≥ m.

![Fidelity exponent and outbound communication bound](bounds.png)

The left plot compares exponents per W target. The dashed line is only a lower bound on the unrestricted exponent. The right plot is a converse for any sender, with c = log₂(3) − 4/3 ≈ 0.2516291674 classical bits per W target. The exact unrestricted vanishing-error conversion rate remains open. [Vector figure](bounds.pdf).

## Reproduction

Use Python 3.12.3 with NumPy 2.5.5, SciPy 1.18.1 and Matplotlib 3.11.2. The last two Python commands use the proposal's [pinned script](https://github.com/QingyunQian/OpenProblemHunter/blob/50ffd7acec190a02f4d8d46ae61e3d440b2b9e3d/proposals/ghz-to-w-locc-distillation-rate/verify.py). The optional PDF build needs Pandoc and TeX Live with newtx and sourcesanspro.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 -IB submission/check.py
python3 -IB submission/figure.py
python3 -IB /path/to/verify.py
python3 -IB /path/to/verify.py --check-json submission/candidate.json
pandoc submission/proof.md -o proof.pdf -H style.tex -V geometry:margin=20mm -V papersize:a4 -V fontsize=11pt -V fontfamily:newtxtext -V colorlinks=true
~~~

The [four-leaf certificate](submission/candidate.json) is checked against the construction in §5; add `--write` to regenerate. The [proposal output](certificate_output.txt) checks the product channel and its fidelity only. The [independent tests](submission/check.py) cover communication order via the explicit local matrices, analytic type maximization, sign moments, polar alignment and the critical window. This is an expert-review problem.

[Selected events](trace/actions.jsonl) include UTC timestamps, edited descriptions, search excerpts, technical drafts and checks. Empty output means no retained text. Private information and unrelated work are omitted. The final paper supersedes drafts.

Text and data: [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Code: [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).
