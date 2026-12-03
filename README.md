# int-iScore

**Int**egrated **iScore** - A comprehensive toolkit for protein complex interface analysis from AI predictions and molecular dynamics.

## Overview

int-iScore provides a unified framework for evaluating protein-protein interaction quality from various AI prediction outputs (AlphaFold2, AlphaFold3) and molecular dynamics trajectories. It calculates multiple interface quality metrics including DockQ, SOAP, DOPE, CPscore, buried surface area, clashes, and Ramachandran analysis.

## Features

- **Multi-mode Analysis**: Support for AlphaFold3 with/without reference and MD trajectory snapshots
- **RMSD-based Clustering**: Automatic selection of representative structures from large datasets
- **MPI Parallelization**: Efficient processing of large model collections
- **Comprehensive Metrics**: DockQ, SOAP, DOPE, CPscore, pLDDT, BSA, clashes, Ramachandran
- **CIF/PDB Support**: Handles both AlphaFold3 CIF outputs and traditional PDB files

## Installation

### From Source

```bash
# Clone the repository
git clone https://github.com/lluoto/int-iScore.git
cd int-iScore

# Create conda environment (Python 3.10+ required for freesasa)
conda env create -f env.yml
conda activate int_iscore

# Install the package
pip install -e .

# Extract required SVM models
tar -jxvf cp_svm.tar.bz2
tar -jxvf frustratometer.tar.bz2

# Shape Complementarity is calculated using a standalone Python implementation
# and does not require any additional external dependencies

# CPscore uses a pure-numpy SVM-light evaluator (validated against svm_classify,
# max per-model diff 7e-6), so no Linux-only binary or POSIX shell is needed.
# Frustratometer additionally needs Perl and the AWSEM LAMMPS binary.
```

### Windows (validated)

Use `env-win.yml` (Python 3.11, pybind11 2.13.x). This workspace already has that
environment at `C:\code\.conda`, and the base Anaconda install is intentionally
left without the package:

```powershell
conda env create -f env-win.yml
conda activate int_iScore_win
pip install -e . --no-build-isolation
$env:INT_ISCORE_USE_CPP_MDS = "1"   # optional exact C++ SC path
# optional MODELLER (needs an academic license key)
# conda install -p C:\code\.conda -c salilab modeller=10.8
```

`.conda` is an independent prefix environment (not base Anaconda); install into
it with `-p C:\code\.conda` or its own `python -m pip`, and nothing is written to
base.

`modeller` 10.8 is installed from the salilab channel. Put your academic license
key in

```
C:\code\.conda\Library\modeller\modlib\modeller\config.py
```

`install_dir` is already set correctly; replace `license = r'XXXX'` with your key
(keep the `r'...'` quoting) and restart Python. You can instead pre-set the
`KEY_MODELLER` environment variable, but `config.py` takes precedence - remove
the `license` line to use the env var. Until a valid key is present,
`MODELLER_AVAILABLE` is `False` and SOAP/DOPE fall back to 0, while the rest of
the package still imports and runs. Perl from conda-forge is at
`C:\code\.conda\bin\perl.exe` (5.44).

Frustratometer is Linux-only: the bundled `lmp_serial*` are ELF binaries and the
pipeline uses POSIX shell. On Windows `compute_frustration_score` runs it through
WSL (validation: 7n10 A/B, 137 residues, 5.6 s). The first call creates
`~/.int_iscore_frust_venv` inside the WSL distro and installs Biopython; no Perl
or LAMMPS install is needed in `.conda`. Override with `INT_ISCORE_WSL_DISTRO`
(default `Ubuntu`) or disable with `INT_ISCORE_FRUSTRATOMETER_WSL=0`.

Validated versions in `C:\code\.conda`: Python 3.11.11, numpy 1.26.4, scipy 1.17.1,
biopython 1.85, freesasa 2.2.1, pandas 3.0.6, scikit-learn 1.9.1, matplotlib 3.11.2,
DockQ 2.1.3, pybind11 2.13.6 (`pip check` clean).

## SC Optimization (2026-05-09)

The Shape Complementarity (SC) calculator has been significantly improved:

- **Surface Generation**: Integrated SCASA connolly.py (CCP4 mds Fortran-to-Python
  translation, GPL-3.0) for full Connolly molecular surface generation (convex +
  toroidal + concave patches). Replaces the previous SAS (solvent-accessible surface)
  approximation.
- **Scoring Formula**: Fixed to match CCP4's negate convention: `-(n1.n2) * exp(-w * d^2)`.
- **NN Search Target**: Changed from full surface to trimmed surface (PiA->PiB),
  matching the original Lawrence & Colman (1993) algorithm.

### Verification against CCP4 Reference

| PDB | Chains | SC (int-iScore) | SC (CCP4) | Delta |
|-----|--------|----------------|-----------|-------|
| 6A6I | A-B | 0.607 | 0.616 | -1.5% |
| 5HT2C | A-B | 0.453 | 0.448 | +1.1% |

Both results are within the expected variation of the SCASA reference implementation
(delta <0.02 from CCP4).

### C++ Connolly mds Port (validated)

`sc_backend.cpp` now contains a line-by-line C++ port of `connolly.mds` (convex +
toroidal + concave patches). It is **not** an approximation: on the same interface
atoms it reproduces the Python dot set exactly (coordinates, normals, buried flags).

| PDB | Chains | Dots (py = C++) | SC (py = C++) | mds (py -> C++) | Speedup |
|-----|--------|-----------------|--------------|-----------------|---------|
| 6A6I | A-B | 88,927 | 0.5505 | 10.6 s -> 0.04 s | ~250x |
| 6h4b | A-B | 147,308 | 0.5815 | 25.1 s -> 0.11 s | ~230x |
| 6ii6 | A-B | 176,837 | 0.5846 | 26.1 s -> 0.10 s | ~250x |
| 7B1L | A-B | 183,497 | 0.6498 | 30.8 s -> 0.11 s | ~280x |

Extended validation: 11 interfaces (1,386,977 dots total) with 100% dot/flag parity
and identical SC values, mds speedups 210x-335x. Trim and scoring are ported as well
(exact KD-tree nearest neighbour + C++ median), giving identical buried/trimmed
counts and SC on all 11 cases (score stage 2x-4x faster, 0.02-0.06 s).

Enable it with `INT_ISCORE_USE_CPP_MDS=1` (or `sc_hts.py --cpp-mds`); the extension
is loaded lazily so the pure-Python path is unaffected. The `int-iscore` CLI accepts
`--cpp-mds` for `af3-ref`, `md` and `af3-nonref`, and chain groups use `-c A B : C D`
(comma groups such as `-c A : B,C` are also expanded). End-to-end `calculate_sc`
drops from ~11 s to ~0.15 s per interface (mds + trim/score both in C++). Build
requires `pybind11<3`: pybind11
3.1.0 produces a module that crashes on import under Anaconda Python 3.11.7
(`MSC v.1916`), while 2.13.x works on both 3.11.7 and 3.11.11.

### SCASA License

The Connolly molecular surface generation (`connolly.py`) is derived from the
[SCASA](https://github.com/WhalleyT/SCASA) project and is distributed under the
**GNU General Public License v3.0 (GPL-3.0)**. See `SCASA_LICENSE` for details.
```

### High-Throughput SC Engine

Two frontends — one backend — for screening 10,000+ protein complexes with CCP4-grade accuracy (±2%).

#### Python Frontend (Recommended)

Pure Python batch scheduler. No C++ compilation, no intermediate files, no cross-language popen overhead.

```bash
# Single PDB (outputs SC score to stdout)
python3 sc_hts.py complex.pdb A B

# Multi-chain partner: A scored against B+C as one molecule
python3 sc_hts.py complex.pdb A "B,C"

# Batch mode from CSV (pdb_path,chain1,chain2,mode[,pdb_id])
python3 sc_hts.py --batch jobs.csv --output results.csv --workers 4
```

Chain specs accept comma or `+` separated groups (e.g. `B,C` or `B+C`); groups are
merged into a single molecule for SC, matching the CCP4 convention for multi-chain
partners.

**Key features:**
- multiprocessing with spawn context (fork-safe for C++ extensions)
- maxtasksperchild=50 — periodic worker restart to prevent memory leaks
- Per-task fault isolation — single PDB crash can't bring down the batch
- Zero intermediate files — all dispatching in-memory
- Optional `--cpp-mds` for the validated C++ surface port (11-job batch: 3.7 s -> 2.6 s,
  4.19 jobs/s on 4 workers)

#### C++ Frontend (Legacy)

Pre-compiled C++17 binary, same backend. Useful when Python is not available.

```bash
g++ -std=c++17 -O3 -fopenmp -I. sc_hts.cpp -o sc_hts

# Single PDB
./sc_hts complex.pdb A B

# Batch mode
./sc_hts jobs.csv ? ? 2
```

#### Batch Scaling

| Workers | Wall (26 PDBs) | Jobs/s | Bottleneck |
|---------|----------------|--------|------------|
| 1       | 239 s          | 0.11   | CPU        |
| 4       | 73 s           | 0.36   | Disk I/O   |
| 8       | 63 s           | 0.41   | Disk I/O   |
| 10+     | ~66 s          | ~0.39  | Disk I/O   |

Bottleneck is disk I/O. The server stores PDBs on a mechanical HDD (7.3 TB, NTFS via FUSE, ~12 MB/s sequential). Beyond 4 workers, the disk is saturated.

Estimated throughput for 1000 complexes (A-B pair):
- Current (HDD): ~40 min
- With SSD: ~20 min

#### Score Verification

| PDB   | Chains | int-iScore | CCP4 ref | Delta |
|-------|--------|------------|----------|-------|
| 6A6I  | A-B    | 0.585      | 0.616    | -1.5% |
| 5HT2C | A-B    | 0.453      | 0.448    | +1.1% |

Scores stable within CCP4 tolerance (< 0.02).

Dependencies: Python 3.10+, int_iscore package, numpy. C++ frontend also requires g++ 9+, OpenMP, nanoflann.hpp (bundled).

### Orientation score

`Orientation score = 1/2 * Bundle score + 1/2 * TM median score`

- `Bundle score = Ta . Tb = cos(theta)` uses the directed topology z axes.
  `--invert-direction` enables the legacy negated convention.
- `TM median score = median[ TMi(chain A, r) * TMi(chain B, r) ]`, pairing TMi
  values by shared numeric residue ID.

Both terms are computed from precomputed columns, so batch scoring needs no structures:

```bash
int-iscore orientation -i jobs.csv -o scored.csv
# or
python -m int_iscore.core.orientation -i jobs.csv -o scored.csv
```

Accepted CSV layouts:

| Field | Accepted columns |
|-------|------------------|
| Ta | `Ta`, `TA`, `bundle_a`, or `Ta_x`/`Ta_y`/`Ta_z` |
| Tb | `Tb`, `TB`, `bundle_b`, or `Tb_x`/`Tb_y`/`Tb_z` |
| TMi A | `tm_a`, `TMi_A`, `tmi_a` |
| TMi B | `tm_b`, `TMi_B`, `tmi_b` |

Vectors accept `"x,y,z"`, `[x, y, z]` or `{"x":..,"y":..,"z":..}`. TMi accepts
`"1:0.9;2:0.8"`, `{"1": 0.9, "2": 0.8}` or `[0.9, 0.8]` (1-based indices).
The module writes `orientation_score`, `bundle_score` and `tm_median_score`,
and `create_int_score_pipeline` folds `orientation_score` into `int_iscore`
when the column is present.

Python API: `from int_iscore import bundle_score, tm_median_score, orientation_score, compute_orientation`.


### Dependencies

**Core Requirements:**
- Python 3.10+ (required for freesasa)
- numpy >= 1.20.0
- scipy >= 1.7.0
- biopython >= 1.79
- freesasa >= 2.1.0
- tqdm >= 4.62.0
- matplotlib >= 3.5.0
- scikit-learn >= 1.0.0

**Optional:**
- mpi4py >= 3.1.0 (for parallel processing)
- modeller >= 10.0 (for SOAP/DOPE scoring)

**External Software:**
- Qhull (for Voronoi tessellation in intercaat)
- DockQ (included in package)
- Modeller license (for SOAP scoring)

## Quick Start

### Mode 1: AlphaFold3 with Reference (DockQ calculation)

```bash
# Binary interface (A interacts with B)
int-iscore af3-ref \
    -i /path/to/af3/output \
    -c A B \
    -n my_analysis \
    -o results/

# Multi-chain interface (A interacts with B and C) - using first chain as query
int-iscore af3-ref \
    -i /path/to/af3/output \
    -c A B C \
    -n my_analysis \
    -o results/

# Complex interface (A interacts with B, C, D, E) - using first chain as query
int-iscore af3-ref \
    -i /path/to/af3/output \
    -c A B C D E \
    -n my_analysis \
    -o results/

# Multiple query chains (A and B both interact with C, D, E) - use ':' separator
int-iscore af3-ref \
    -i /path/to/af3/output \
    -c A B : C D E \
    -n my_analysis \
    -o results/
```

### Mode 2: Molecular Dynamics Snapshots

```bash
# Binary interface
int-iscore md \
    -i /path/to/trajectories \
    -c A B \
    --cluster-method spectral \
    --n-clusters 20 \
    -n md_analysis

# Multi-chain interface (A interacts with B and C)
int-iscore md \
    -i /path/to/trajectories \
    -c A B C \
    --cluster-method spectral

# Multiple query chains (A,B both interact with C,D,E)
int-iscore md \
    -i /path/to/trajectories \
    -c A B : C D E \
    --cluster-method spectral
```

### Mode 3: AlphaFold3 without Reference

```bash
# Binary interface
int-iscore af3-nonref \
    -i /path/to/af3/output \
    -c A B \
    --format cif \
    -n my_analysis

# Multi-chain interface (A interacts with B, C, D)
int-iscore af3-nonref \
    -i /path/to/af3/output \
    -c A B C D \
    --format cif

# Multiple query chains (A,B both interact with C,D,E)
int-iscore af3-nonref \
    -i /path/to/af3/output \
    -c A B : C D E \
    --format cif
```

## Project Structure

```
int-iScore/
├── src/int_iscore/
│   ├── __init__.py
│   ├── cli.py                 # Command-line interface
│   ├── core/
│   │   ├── __init__.py
│   │   ├── metrics.py         # Core metric functions
│   │   └── parser.py         # Argument parsing
│   ├── modes/
│   │   ├── __init__.py
│   │   ├── af3_reference.py   # AF3 with reference mode
│   │   ├── af3_nonref.py     # AF3 without reference mode
│   │   └── md_snapshots.py   # MD trajectory mode
│   └── utils/
│       ├── __init__.py
│       ├── sc_ec.py           # SC calculation interface
│       └── sc_calculator.py  # Standalone SC implementation
├── intercaat_functions.py     # Intercaat contact detection
├── intercaat_config.ini       # Intercaat configuration
├── svmlight/                  # CPscore SVM models
├── reference/                 # Reference structures
└── README.md
```

## Interface Metrics

| Feature | Range | Description |
|---------|-------|-------------|
| DockQ | [0, 1] | Global docking quality vs reference |
| SOAP | [0, 1] | Statistical potential score |
| DOPE | [0, 1] | Discrete optimized protein energy |
| CPscore | [0, 1] | Contact preference score |
| BSA | [0, ∞] | Buried surface area (Å²) |
| SC | [0, 1] | Shape complementarity (standalone) |
| pLDDT | [0, 100] | Local prediction confidence |
| iPTM | [0, 1] | Interface PTM score |
| Clashes | [0, ∞] | Atomic steric clashes |
| Ramachandran | [0, 100]% | Favored region percentage |

### Shape Complementarity (SC)

Shape complementarity measures how well two protein surfaces fit together geometrically.
The current SC path is a standalone Python implementation inspired by Lawrence & Colman (1993)
J. Mol. Biol. 234: 946-950 and calibrated against the original CCP4 `sc` program.

Current implementation details:
- Uses CCP4-like parameter defaults (`DOT_DENSITY=15`, `TRIM=1.5`, `WEIGHT=0.5`, `INTERFACE=8`)
- Uses a copied CCP4-style `sc_radii.lib` atom-radius table
- Uses a Python SES/surface approximation rather than the original CCP4 Connolly surface engine
- Uses combined-molecule scoring for multi-chain partners in the active package path

Current limitations:
- **Binary two-chain interfaces are the most reliable use case today**
- **Three or more chains in one SC molecule are still limited**: the active package supports combined
  query/partner chain groups, but the current Python surface model is still an approximation and can
  deviate noticeably from CCP4, especially for multi-chain partner surfaces such as `A:(B+C)`
- Large structures can be slow and memory-intensive in the Python implementation
- The current Python SC implementation is **not yet a full replacement** for the original CCP4 Connolly
  surface construction on all datasets

Practical recommendation:
- For routine binary-interface scoring, the current Python SC path is usable
- For high-confidence validation, especially multi-chain SC or publication-grade comparison,
  cross-check against the original CCP4 `sc` program

### Preliminary-result caution

Current interface-analysis results should be treated **cautiously** for:
- multi-chain SC problems where one partner is composed of three or more chains
- membrane-protein systems

Reason:
- SC in the active package is still an approximation to the original CCP4 `sc` geometry engine
- multi-chain partner surfaces can behave differently from simple binary interfaces
- membrane-protein systems may stress both SC and legacy benchmarking assumptions

In practice:
- binary soluble interfaces are the most reliable current use case
- multimer and membrane-protein results should be treated as **preliminary** until further backend refinement and validation are completed

See `CURRENT_STATUS_SC_BSA.md` in the repository root for the current bottlenecks, benchmark notes,
and proposed next implementation step.

## Configuration

### Intercaat Configuration

Edit `intercaat_config.ini` to configure Voronoi tessellation:

```ini
[qvoronoi_path]
qvoronoi_bin = /path/to/qhull/bin/
executable_name = qvoronoi Fi
run_python_version = no  # Set to 'yes' to use scipy instead
```

### Chain Specification

The `-c` argument specifies which chains form the interface using a **hub-and-spoke model**:

#### Without separator (first chain is query):
- **First chain**: Query chain (main protein of interest)
- **Remaining chains**: Interaction chains (binding partners)

| Example | Description |
|---------|-------------|
| `-c A B` | Interface between chain A and chain B |
| `-c A B C` | Interface between chain A and chains B+C |
| `-c A B C D E` | Interface between chain A and chains B+C+D+E |

#### With `:` separator (multiple query chains):
Use `:` to explicitly separate query chains from partner chains.

| Example | Description |
|---------|-------------|
| `-c A : B` | Interface between chain A and chain B |
| `-c A : B C` | Interface between chain A and chains B+C |
| `-c A B : C D` | **A and B** each interface with **C and D** |
| `-c A B C : D E` | **A, B, C** each interface with **D and E** |

#### Example scenarios:

```bash
# Single query, multiple partners
# Complex like: A-B-C where A is the main protein
-c A B C

# Multiple queries, multiple partners
# Complex like: (A,B)-(C,D,E) where A,B are one subunit and C,D,E are another
-c A B : C D E

# Binary complex: A-B
-c A B
# or
-c A : B
```

**Note**: The interface metrics (contacts, clashes, BSA) are calculated between ALL query-partner pairs.

## MPI Parallelization

For large datasets, enable MPI to distribute work across cores:

```bash
# 4 processes
mpirun -np 4 int-iscore af3-ref -i /path/to/data -c A B --mpi

# Or with SLURM
srun -n 16 int-iscore md -i /path/to/trajectories -c A B --mpi
```

## Output

The tool generates a CSV file with columns:
- `filename`: Input file name
- `average_plddt`: Mean pLDDT score
- `ranking_score`: AlphaFold ranking metric
- `iptm/ptm`: Interface/full PTM scores
- `dope/soap`: Structure quality scores
- `dockq`: DockQ vs reference (af3-ref mode only)
- `sc`: Shape complementarity score
- `cpscore`: Contact preference score
- `frustration_score`: Configurational frustration (Frustratometer2) sum over interface
- `bsa`: Buried surface area
- `interface_plddt`: Mean pLDDT at interface
- `ramachandran`: PROCHECK-style phi/psi analysis
- `interface_residues`: List of interface residue IDs

## Frustration Scoring (Frustratometer2)

The toolkit integrates [Frustratometer2](https://github.com/proteinphysiologylab/frustratometer2)
for configurational frustration analysis of protein-protein interfaces. Frustration scores
quantify the energetic local frustration at residue-residue contacts based on a
AWSEM/LAMMPS statistical mechanics pipeline.

### Integration

- **Active pipeline**: `md_snapshots.py` computes `frustration_score` for each
  trajectory snapshot by calling `core.metrics.compute_frustration_score()`
- **Legacy wrapper**: `int-iscore-frustration-legacy` preserves the original
  frustratometer2 batch workflow for standalone use

### Method

For each interface residue pair, Frustratometer2 computes a Frustration Index (FrstIndex)
comparing the native (or predicted) energy to a decoy ensemble. The `frustration_score`
column reports the sum of all inter-chain FrstIndex values at the interface.

### Dependencies

- Perl 5+ (`/usr/bin/perl`)
- LAMMPS serial binary (`lmp_serial_12`) included in `frustratometer2-master/Scripts/`
- AWSEM data files (included)

### Usage

Frustration scoring in `md-snapshots` mode is automatic when the `frustratometer2-master/`
directory is present in the repository root. No additional configuration is needed.

## Legacy utility wrappers

The package also exposes two legacy compatibility wrappers for historical workflows:

- `int-iscore-frustration-legacy`
- `int-iscore-input-data-legacy`

These wrappers are **not** package-native modes and depend on the full source tree.
They are maintained for backward compatibility only.

Example:

```bash
# Legacy frustratometer batch workflow
int-iscore-frustration-legacy

# Legacy benchmark / input-data generation workflow
int-iscore-input-data-legacy
```

## DockQ Quality Thresholds

| DockQ Range | Quality |
|-------------|---------|
| 0.00 - 0.23 | Incorrect |
| 0.23 - 0.49 | Acceptable |
| 0.49 - 0.80 | Medium |
| >= 0.80 | High |

## Ramachandran Quality Thresholds

- **> 95% in favored regions**: Good model
- **90-95%**: Acceptable
- **< 90%**: Poor geometry

## Citation

If you use int-iScore in your research, please cite:

```
Luo, Y. (2024). int-iScore: Integrated AI Predictions Interface Analysis Scores Toolkit.
GitHub Repository. https://github.com/lluoto/int-iScore
```

## License

MIT License

## Contact

**Author**: Yulin Luo  
**Email**: luoyl2022@shanghaitech.edu.cn  
**Institution**: ShanghaiTech University

## Acknowledgments

This toolkit integrates several excellent tools:
- [AlphaFold3](https://github.com/google-deepmind/alphafold3)
- [DockQ](https://github.com/bjornwallner/DockQ)
- [CPscore](https://github.com/wallnerlab/ProQDock)
- [Intercaat](https://github.com/eved1018/Intercaat)
- [MODELLER](https://salilab.org/modeller/)
- [freesasa](https://github.com/freesasa/freesasa-python)
