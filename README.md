# polarized-ikkt-alpha3

Companion to *Precision test of leading stringy corrections in polarized IKKT holography: a tale of two edges* (Hewei Frederic Jia, [arXiv:2612.49135](https://arxiv.org/abs/2612.49135)): self-contained analytic derivations in [proofs.pdf](proofs.pdf), exact computer-algebra checks in [checks/](checks), and exact data in [data/](data).

```sh
git clone --recursive https://github.com/heweifred/polarized-ikkt-alpha3.git && cd polarized-ikkt-alpha3
python checks/total_derivative.py          # Python 3.9+ with numpy
python checks/puncture.py
WolframKernel -script checks/matrix.wl     # a Wolfram kernel
WolframKernel -script checks/boundary.wl
```

The type IIB action at order $\alpha'^3$ and the code that contracts it are due to Aidan Herderschee, Victor Ivo, Henry W. Lin, and Yifan Wang, *Completing the Leading Stringy Corrections to Type II Supergravity*, [arXiv:2612.25096](https://arxiv.org/abs/2612.25096).
Their repository is the unmodified submodule `external/alpha3-bosonic-action` (commit `6d9264d`).
