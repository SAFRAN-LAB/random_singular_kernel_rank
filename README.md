# random_singular_kernel_rank

Reproducible MATLAB source code for the numerical experiments in:

> **"Rank of Matrices Arising out of Singular Kernel Functions"**  
> Sumit Singh and Sivaram Ambikasaran  


---

## 📌 Overview

This repository provides parallelized MATLAB implementations to study the empirical mean and variance of the numerical $\varepsilon$-rank of dense kernel matrices arising from randomly distributed source and target particles in $d$-dimensional unit hypercubes ($d \in \{1, 2, 3\}$).

Key features of the implementation:
- **Interaction Geometries:** Supports well-separated far-field blocks ($d' = -1$) as well as adjacent hypercubes sharing a vertex ($d' = 0$), edge ($d' = 1$), or face ($d' = 2$).
- **Particle Distributions:** Supports i.i.d. uniform sampling on $(0,1)^d$ (`'uniform'`) and truncated two-component Gaussian Mixture Model sampling (`'gmm'`).
- **Seven Benchmark Kernels:** Evaluates both singular (3D Laplace, 2D Laplace, 3D Helmholtz) and smooth/radial kernels ($\mathcal{K}_1$ through $\mathcal{K}_7$).
- **Exact Numerical Rank:** Computes the numerical $\varepsilon$-rank via economy-sized Singular Value Decomposition (`svd(K, 'econ')`) at spectral tolerance $\varepsilon = 10^{-12}$.

---

## 📂 Repository Structure

```text
📂 random_singular_kernel_rank/
│
├── 📂 src/                                     # Core helper routines
│   ├── get_random_grid.m                       # Generates particle grids in 1D, 2D, and 3D
│   ├── generate_kernel_matrix_and_get_rank.m   # Assembles kernel matrix 
│   ├── ker_fun.m                               # Evaluates kernels K_1 through K_7
│   ├── get_rank.m                              # Computes numerical epsilon-rank via economy SVD
│   └── print_dmonain_details.m                 # Prints domain interaction geometry to console
├── 📂 tests/                                   # Driver scripts for all numerical experiments
│   ├── main_1D.m                               # 1D far-field and vertex-sharing experiments
│   ├── main_2D.m                               # 2D far-field, vertex-, and edge-sharing experiments
│   ├── main_3D.m                               # 3D far-field, vertex-, edge-, and face-sharing experiments
│   └── main_GMM_2D.m                           # 2D Gaussian Mixture Model clustering experiments 
├── 📂 output/                                  # Auto-created directory for saved plots and rank samples (git-ignored)
├── .gitignore
├── LICENSE
└── README.md
```


## 🛠️ Getting Started Locally
Follow these steps to clone and execute this codebase on your local machine.

###  Clone the repository:
```
git clone https://github.com/SAFRAN-LAB/random_singular_kernel_rank.git
cd random_singular_kernel_rank
```
### Requirements
- MATLAB (R2022a or later recommended)
- Parallel Computing Toolbox (`parpool / parfor`)

## 🚀 Usage
### Run an experiment in MATLAB:
To verify your installation and setup, execute the baseline example. Open any driver script inside `tests/` (for example, `tests/main_2D.m`) and click Run (or run from the MATLAB Command Window):

```matlab
run('tests/main_2D.m')
```
Each script automatically resolves `../src`, attaches the helper functions to the parallel pool, and saves output histograms (`.pdf`) and rank arrays (`.mat`) into `output/`.

Upon execution, the script displays the configuration of the domains and reports the mean rank and variance:

```
-----------------------------------------------------------
-----------------------------------------------------------

The experiment is done for kernel_1.
The domains are 2-dimensional.
The domains share a vertex.

-----------------------------------------------------------
-----------------------------------------------------------
Matrix size is = 225 x 225 

Mean rank of the Kernel Matrix: 53.3940
Variance of rank of the Kernel Matrix: 26.5519

-----------------------------------------------------------
Matrix size is = 484 x 484 

Mean rank of the Kernel Matrix: 62.6000
Variance of rank of the Kernel Matrix: 36.2044

-----------------------------------------------------------
Matrix size is = 961 x 961 

Mean rank of the Kernel Matrix: 71.0620
Variance of rank of the Kernel Matrix: 38.8038

-----------------------------------------------------------
```

## ⚙️ Configuration & Kernel Reference
You can customize the experiment parameters directly at the top of each script in tests/:
### 1. Kernel Choices (`kernel_choice`)
| Identifier | Paper Notation | Kernel Function $\mathcal{K}(x, y)$ | Description |
| :--- | :---: | :--- | :--- |
| `'kernel_1'` | $\mathcal{K}_1$ | $\dfrac{1}{\|x - y\|_2}$ | 3D Laplace Green's function |
| `'kernel_2'` | $\mathcal{K}_2$ | $\log(\|x - y\|_2)$ | 2D Laplace Green's function |
| `'kernel_3'` | $\mathcal{K}_3$ | $\sin(\|x - y\|_2)$ | Oscillatory smooth kernel |
| `'kernel_4'` | $\mathcal{K}_4$ | $\dfrac{\exp(i\|x - y\|_2)}{\|x - y\|_2}$ | 3D Helmholtz kernel ($\kappa = 1$) |
| `'kernel_5'` | $\mathcal{K}_5$ | $\dfrac{1}{\sqrt{1 + \|x - y\|_2}}$ | Inverse multiquadric-type kernel |
| `'kernel_6'` | $\mathcal{K}_6$ | $\exp(-\|x - y\|_2)$ | Matérn ($\nu = 1/2$) covariance kernel |
| `'kernel_7'` | $\mathcal{K}_7$ | $\|x - y\|_2$ | Polyharmonic radial basis function |

### 2. Domain Interaction & Grid Parameters
- `Dim`: Spatial dimension $d \in \{1, 2, 3\}$.
- `d_prime`: Dimension $d'$ of the shared hyper-surface:
  - `-1` — Far-field (well-separated unit hypercubes, set `far_distance = 2`)
  - `0` — Vertex-sharing (`far_distance = 1`)
  - `1` — Edge-sharing in 2D and 3D (`far_distance = 1`)
  - `2` — Face-sharing in 3D (`far_distance = 1`)
- `n_Point`: Number of particles per coordinate direction ($n =$ n_Point $^{\text{Dim}}$).
- `total_Num_of_Exp`: Number of Monte Carlo realizations (`2000` for $n \le 8{,}100$; `500` for $n > 8{,}100$).
- `tol`: Spectral rank truncation threshold (`1e-12`).

## 👥 Authors & Acknowledgments

* **Sumit Singh** — Department of Mathematics & Wadhwani School of Data Science and AI, IIT Madras ([Email](mailto:sumit1315singh@gmail.com) / [ORCID](https://orcid.org/0009-0002-5581-5349))
* **Sivaram Ambikasaran** — Department of Mathematics & Department of Data Science and AI, IIT Madras ([Email](mailto:sivaambi@dsai.iitm.ac.in) / [ORCID](https://orcid.org/0000-0003-2978-6281))

Developed at the **SAFRAN Research Lab**, Indian Institute of Technology Madras, Chennai, India.

---

## 📄 License

This project is licensed under the MIT License — see the [LICENSE](LICENSE) file for details.


---

## 📜 Citation

If you find this codebase, algorithmic framework, or theoretical analysis helpful in your research, please cite our manuscript:

```bibtex
@article{singh2025rank,
  title={Rank of Matrices Arising out of Singular Kernel Functions},
  author={Singh, Sumit and Ambikasaran, Sivaram},
  journal={arXiv preprint arXiv:2510.14920},
  year={2025}
}
```
