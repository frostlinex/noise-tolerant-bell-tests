# Bell tests that tolerate both loss and noise

**If a Bell test loses too many particles, it proves nothing. This repository contains new tests that still work when each side detects less than half of its particles and the state has 1% white noise.** It has a paper, the inequalities as data files, and two programs that check them.

[Read the paper (PDF)](paper/bell-tests.pdf) · [Read the specification](spec/SPEC.md) · [Zenodo record, DOI 10.5281/zenodo.25728020](https://doi.org/10.5281/zenodo.25728020)

## Results

Two parties share a maximally entangled state of local dimension d. Each chooses one of a few settings, and each loses its particle with probability 1 − η. No trial is dropped. The table shows the efficiency η above which no local model can explain the data.

| Test | d | Settings per party | No noise | 1% noise | 2% noise |
|---|---|---|---|---|---|
| T10 | 8 | 10 | 0.6325 | 0.6439 | 0.6559 |
| T12 | 8 | 12 | 0.5774 | 0.5896 | 0.6027 |
| T15 | 8 | 15 | 48/97 ≈ 0.4949 | 0.5082 | 0.5212 |
| T30 | 8 | 30 | 0.4822 | 0.4982 | 0.5158 |
| T18 | 16 | 18 | 0.4709 | 0.4878 | 0.5065 |
| **T24S** | **16** | **24** | **1/√6 ≈ 0.4083** | **0.4274** | **0.4494** |
| Two qubits, for comparison | 2 | 2 | 0.6667 | 0.7424 | 0.7648 |

- **Earlier results.** The best proved value for d = 16 that we know of was 0.516, with 4320 settings ([Xu et al. 2023](https://arxiv.org/abs/2205.05098)). The paper lists other earlier results.
- **A general bound.** The paper proves a bound for any list of bases and a product rule. Together they give (8/15)^k in dimension 8^k without noise.
- **One exact value.** For the 15 settings without noise, 48/97 cannot be improved. There is a local model at that point.

## Limits

- The results are theoretical. An experiment would need one pair of particles that carries three or four entangled qubit pairs at once, and joint measurements with 8 or 16 results.
- A violation at low efficiency does not by itself give a secure key or certified randomness.
- Apart from 48/97 we do not claim that any number is optimal.
- Our literature search was targeted, not exhaustive. Please open an issue if you know an earlier result or find an error.

No human expert has reviewed this work.

## Check it

You need Python 3.9 or later and a C++17 compiler.

```sh
sh verify_all.sh 4                # 4 threads, a minute or two
sh verify_all.sh 4 --with-T30     # adds the 30-setting test, 2 to 4 hours of processor time
```

The program rebuilds the measurements from Pauli matrices, computes the quantum values as exact fractions and proves each local bound by exhaustive search in integers. It then lowers each bound by one and checks that a local strategy exceeds it.

The second program was written by a separate AI agent that saw only the specification and the data files. It confirms all nine inequalities, including T30, and needs numpy:

```sh
cd verifier-independent && ./run_all.sh     # 5 to 10 minutes on a fast laptop, about 30 on a small server
```

## Contents

| Path | Contents |
|---|---|
| [paper/](paper/) | The paper and its LaTeX source |
| [spec/](spec/) | The specification, nine inequalities and the local model at 48/97 |
| [verifier/](verifier/) | The first program |
| [verifier-independent/](verifier-independent/) | The second program and its [report](verifier-independent/REPORT.md) |
| [model/](model/) | Noise curves and trial numbers, computed in floating point |

The files T24 and T24_noiseless are earlier inequalities for the same 24 settings as T24S. The paper does not use them. They are kept as extra checks.

## Use of AI

AI did most of the research and writing. Anthropic's Claude Opus 5.6 found the inequalities, proved the theorems and wrote the first program. A separate agent with the same model wrote the second program, so shared errors are possible. Claude also wrote the paper and prepared this release. The author directed the work and takes responsibility for it.

## License

[MIT](LICENSE). The text of the paper is also available under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
