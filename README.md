# Synthesized Digital Circuits as Complex Networks

Re-testing whether digital circuits are small-world networks with power-law degree distributions, and whether community detection can recover a CPU's modules from its wiring alone.

**Course:** CSCI 4430 Complex Networks, Fall 2026

---

## Research questions

Ferrer i Cancho, Janssen and Solé ([*Phys. Rev. E* 64, 046119, 2001](https://doi.org/10.1103/PhysRevE.64.046119)) reported two things about electronic circuits. They are small-world networks, and large logic circuits have a power-law degree distribution with an exponent of about 3 and a sharp cutoff. Their small-world comparisons were against purely random graphs, and their power laws were judged by eye on binned plots.

- **RQ1 (reproduction).** Do synthesized circuits still look small-world, with cut-off power-law degree distributions, when they are compared against degree-preserving null models and tested with the method of Clauset, Shalizi and Newman (2009)?
- **RQ2 (designer intent).** Can community detection (Leiden) recover the 10 modules of the SERV RISC-V CPU from its flattened wiring alone?

## Main findings

**1. The 2001 counts reproduce, but a fair baseline splits the circuits in two.**

On the same benchmark family (ISCAS'89), 13 of 29 circuits are more clustered than the 2001 random-graph formula predicts (2001: 25 of 51), and clustering grows with circuit size (Spearman 0.79). Against a null model that keeps every gate's degree, the picture changes:

- Large sequential circuits stay far more clustered than chance: s38417 at 186×, s38584 at 28×, SERV at 6.1×.
- Optimized combinational logic falls below chance: multiplier 0.1×, sin 0.4×.

![The 2001 paper's Figure 4 redrawn for 50 circuits](figures/fig1_2001_fig4_redrawn.png)

**2. γ ≈ 3 comes from the method, not from a power law.**

The 2001 method (octave bins and a least-squares line) gives γ = 3.17 for s38417 and 3.06 for s38584, matching the paper. The maximum-likelihood fit with a proper fit test rejects the power law for every degree distribution large enough to test (p < 0.002), and a lognormal often fits better.

![Degree distribution of s38417, fitted both ways](figures/fig3_degree_s38417.png)

**3. Wiring carries much, but not all, of the design.**

Leiden on a weighted clique graph recovers SERV's modules with an adjusted mutual information of 0.65, where chance is 0. That holds across a wide range of resolutions. bufreg is found almost exactly (F1 0.95), while rf_if and decode are split up. The designer's own modules score a modularity of 0.68, below the 0.74 that Leiden finds.

![Resolution sweep on SERV](figures/fig6_rq2_resolution_sweep.png)

## Repository layout

```
project_run.py      all analysis, in five stages (survey, core, rq2, sensitivity, compare)
make_figures.py     figures/ from results/ ("slides" mode for large-text versions)
synth.sh            rebuilds data/ from the Verilog and .bench sources (needs Yosys)
requirements.txt    pinned Python packages
data/               the 50 input netlists
  iscas89/          29 ISCAS'89 circuits (.bench, gate level)
  epfl/             20 EPFL designs (Yosys JSON, gzipped)
  serv/             SERV (Yosys JSON, gzipped)
results/            every result as CSV
  cache/            per-circuit results (JSON) and raw degree/fanout data (.npy)
figures/            every figure as PNG and PDF; figures/slides/ has the presentation versions
```

## Quick start

```bash
pip3 install -r requirements.txt

python3 project_run.py              # all five stages, in order
python3 project_run.py survey rq2   # or only the stages you name
python3 make_figures.py             # figures/ (add "slides" for the presentation versions)
```

Finished circuits are cached in `results/cache/`, so a rerun only computes what is missing. `--fresh` ignores the cache for the stages named. Every random step is seeded from the circuit's name and the stage, so a rerun gives identical numbers.

## The five stages

| Stage | Circuits | What it does | Writes |
|---|---|---|---|
| `survey` | all 50 | Wire-graph clustering *C* and path length *L* against the 2001 random-graph formulas and a degree-preserving null model | `survey.csv` |
| `core` | 12 | Clique graph against its own null model; power-law fits to fanout and wire-graph degree, with fit tests, likelihood-ratio comparisons and the 2001 octave-bin method | `clique.csv`, `fits.csv`, `xmin_profile.csv` |
| `rq2` | SERV | Leiden on three graphs, at resolution 1 and across a sweep from 0.05 to 5, scored against the 10 modules | `rq2.csv`, `rq2_modules.csv`, `rq2_sweep.csv` |
| `sensitivity` | 6 small + checks | Clique cap and swap count moved; sampled vs exact path length; the fit test's power at small sample sizes | `sensitivity.csv`, `path_check.csv`, `power_check.csv` |
| `compare` | all 50 | Our counts next to the numbers the 2001 paper reports | `compare_2001.csv` |

## Data

| Family | Circuits | Cells | Source | How the netlist was made |
|---|---|---|---|---|
| ISCAS'89 | 29 | 13 – 23,815 | Brglez, Bryan & Kozminski (1989), via [ispras/hdl-benchmarks](https://github.com/ispras/hdl-benchmarks) | Gate-level `.bench` files used as given. Files in the mirror that are not netlists are skipped, as are the ".1" re-releases when the original is present |
| EPFL | 20 | 99 – 163,255 | Amarù, Gaillardon & De Micheli (2015), [lsils/benchmarks](https://github.com/lsils/benchmarks) (MIT) | Yosys `synth -flatten` |
| SERV | 1 | 598 | Kindgren, [olofk/serv](https://github.com/olofk/serv) (ISC) | Yosys `synth` with hierarchy kept, then `flatten`, so every cell's name records its module |

All synthesis used **Yosys 0.71**. Gate counts change between Yosys versions (SERV has 598 cells with 0.71 and 591 with another build), so the exact netlists are committed. `synth.sh` regenerates them.

## How a netlist becomes a network

A netlist is a hypergraph: each net has one driver and any number of sinks.

![One net and the links it adds to each graph](figures/fig0_construction.png)

- **Wire graph** (RQ1): cells and primary inputs are nodes, with one link from each net's driver to each of its sinks. This is the construction the 2001 paper used.
- **Clique graph:** every pair of cells on a net is linked, with nets over 50 cells left out. Its clustering is high by construction, so it is compared against its own null model.
- **Weighted clique graph** (RQ2): every net, with weight 1/(s − 1) per pair on a net of s cells, summed over shared nets.
- SERV's clock and reset nets are removed from every graph.

## Methods in brief

- **Small-world measures:** Watts–Strogatz clustering, and the mean shortest path on the giant component. Path length is exact up to 6,000 nodes and sampled from 400 start nodes above that, which stays within 1.7% of exact (`path_check.csv`).
- **Null models:** degree-preserving edge swaps (Maslov & Sneppen 2002), 10 × E per shuffle.
  - On (driver, sink) pairs they keep every fan-in and fanout.
  - On (cell, net) memberships they keep every net's size (Newman, Strogatz & Watts 2001; Chodrow 2020).
- **Power laws:** Clauset, Shalizi & Newman (2009) through the `powerlaw` package (Alstott et al. 2014), with the α range widened to 1–30.
  - Fit test with 500 synthetic data sets, or 2,500 when p ≥ 0.05; p < 0.1 rejects.
  - Likelihood-ratio comparisons with an exponential cutoff and a lognormal (Vuong 1989).
- **Communities:** Leiden (Traag et al. 2019) with the RB configuration model (Reichardt & Bornholdt 2006), 10 seeds per setting.
  - Main score: AMI (Vinh et al. 2010). Also reported: NMI, ARI, a shuffled-label baseline and per-module F1.

## Requirements

Python 3.13 with the packages in `requirements.txt` (python-igraph, leidenalg, powerlaw, scikit-learn, numpy, scipy, matplotlib). Rebuilding the netlists also needs [Yosys](https://github.com/YosysHQ/yosys) (or `pip install yowasp-yosys`).

## References

- R. Ferrer i Cancho, C. Janssen, R. V. Solé. Topology of technology graphs: Small world patterns in electronic circuits. *Phys. Rev. E* 64, 046119 (2001).
- D. J. Watts, S. H. Strogatz. Collective dynamics of 'small-world' networks. *Nature* 393, 440–442 (1998).
- A. Clauset, C. R. Shalizi, M. E. J. Newman. Power-law distributions in empirical data. *SIAM Review* 51, 661–703 (2009).
- S. Maslov, K. Sneppen. Specificity and stability in topology of protein networks. *Science* 296, 910–913 (2002).
- M. E. J. Newman, S. H. Strogatz, D. J. Watts. Random graphs with arbitrary degree distributions and their applications. *Phys. Rev. E* 64, 026118 (2001).
- P. S. Chodrow. Configuration models of random hypergraphs. *J. Complex Networks* 8, cnaa018 (2020).
- V. A. Traag, L. Waltman, N. J. van Eck. From Louvain to Leiden: guaranteeing well-connected communities. *Sci. Rep.* 9, 5233 (2019).


## Acknowledgements

Developed with assistance from Claude (Anthropic), which was used for learning the libraries, writing and debugging code, producing figures and drafting text. All results were checked by hand.

## License

The code is released under the MIT License (see `LICENSE`). The netlists in `data/` keep the licenses of their sources, listed under [Data](#data).
