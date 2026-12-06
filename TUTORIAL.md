# Adaptive String Method tutorial with Amber 24: ATP hydrolysis in the Zika virus NS3 helicase

**Exploring a QM/MM reaction mechanism and its free energy profile with the Adaptive String Method (ASM) in Amber 24**

*Adrián García-Martínez · Universitat de València*

This tutorial walks through a real ASM calculation run with **Amber 24**, where ASM is part of sander: the DFTB3/MM exploration of ATP hydrolysis in the active site of the Zika virus NS3 helicase (ZIKV NS3h) with single-stranded RNA bound. The system is the one studied at the B3LYP-D3/MM level in [J. Am. Chem. Soc. 2026, 148, 37154](https://doi.org/10.1021/jacs.6c11584). All input files and the analysis outputs are in this repository, so every figure below can be regenerated with one command.

---

## Contents

0. [Introduction](#0-introduction)
1. [The system: ZIKV NS3 helicase](#1-the-system-zikv-ns3-helicase)
2. [The method in a nutshell](#2-the-method-in-a-nutshell)
3. [Setting up the calculation](#3-setting-up-the-calculation)
4. [Running and monitoring](#4-running-and-monitoring)
5. [Analysis and results](#5-analysis-and-results)
6. [Troubleshooting and practical tips](#6-troubleshooting-and-practical-tips)
7. [Raw data](#7-raw-data)
8. [References](#8-references)

---

## 0. Introduction

A chemical reaction in an enzyme involves many coordinates at once: bonds that break and form, protons that move, ions that reorganise. Computing a full multidimensional free energy surface over all of them is unaffordable (the *curse of dimensionality*). The string method avoids it: instead of the whole surface it looks for the **minimum free energy path (MFEP)** that connects reactants and products in the space of a few chosen **collective variables (CVs)**, and then computes the free energy only *along* that path.

The quantity we want at the end is the activation free energy, which transition state theory relates to the rate constant:

$$k_{cat} = \frac{k_B T}{h}\, e^{-\Delta G^{\ddagger}/RT}$$

What you will find here:

| Folder | Content |
|---|---|
| [`setup/`](setup) | Everything needed to launch the string: topology, reactant and product structures, CVs, guess, MD template, restraints, launch scripts |
| [`example_replica/`](example_replica) | Input (`3.in`), output (`3.out`) and `3.mdinfo` of one replica, to see what sander prints |
| [`results/`](results) | ASM output: strings, PMFs, convergence, node positions, force constants, replica exchange, path-CV definition, and the umbrella-sampling data of every window (`<node>_final.dat.gz`) |
| [`wham/`](wham) | Output of the WHAM integration of the PMF (all the sampling, and its two halves) |
| [`structures/`](structures) | Active-site PDBs of the stationary points and a multi-model PDB of the whole path |
| [`scripts/`](scripts) | The WHAM program, and Python scripts that prepare its input and produce every figure of this tutorial |
| [`figures/`](figures) | The figures |

To reproduce all analysis figures (only `numpy` and `matplotlib` are needed):

```bash
pip install -r requirements.txt
bash scripts/make_all_figures.sh
```

---

## 1. The system: ZIKV NS3 helicase

NS3h is the helicase domain of the Zika virus NS3 protein. It unwinds the double-stranded RNA intermediates formed during viral replication, and it is a **molecular motor**: it burns ATP to move along the RNA. It belongs to the DExH-box group of superfamily 2 helicases and has three subdomains. ATP binds in the cleft between the two RecA-like subdomains 1 and 2 (the "engine room"), about 19 Å away from the RNA-binding channel that runs between all three subdomains (Figure 1).

<p align="center"><img src="figures/system_overview.png" width="560"></p>

**Figure 1.** ZIKV NS3 helicase with ssRNA and ATP. The three subdomains are labelled 1–3. ATP sits between the RecA-like domains 1 and 2, about 19 Å from the ssRNA. *Image from the ASM workshop presentation (February 2026).*

ATP hydrolysis in NS3h is stimulated by RNA (about 2.5-fold in ZIKV). In the paper we showed that ssRNA binding restricts the active site to a "closed", catalytically competent conformation. The model used here is the AlphaFold3-predicted ternary complex (NS3h + ssRNA + ATP·Mg²⁺), with canonical β,γ-coordination of Mg²⁺, equilibrated with classical MD:

| | |
|---|---|
| Protein | NS3h, 450 residues, ff14SB |
| RNA | 9-nt ssRNA 5′-AGAGAUCAA-3′, OL3 |
| Ligands | ATP (Meagher et al. parameters) + Mg²⁺ |
| Solvent | 26 969 TIP3P waters, 71 Na⁺, 60 Cl⁻ (150 mM, Li/Merz parameters) |
| Size | 88 448 atoms, box 100.3 × 101.5 × 83.7 Å³ |

The topology numbers the protein residues from 1. The residues that matter here are:

| Topology residue | NS3 numbering | Role |
|---|---|---|
| LYS 33 | Lys200 | Walker A (motif I), binds the phosphates |
| THR 34 | Thr201 | Walker A (motif I) |
| GLU 119 | **Glu286** | catalytic base (DExH motif II) |
| ARG 292 | Arg459 | arginine finger (motif VI) |
| ARG 295 | Arg462 | motif VI arginine |
| ATP 451, MG 452 | — | substrate and catalytic Mg²⁺ |
| WAT 15896 | — | nucleophilic water |
| WAT 593–595 | — | water molecules coordinating Mg²⁺ |

---

## 2. The method in a nutshell

The Adaptive String Method (Zinovjev & Tuñón, *J. Phys. Chem. A* 2017) represents the path as a **string of N nodes** in CV space. Each node is a replica of the full system that runs its own QM/MM MD, restrained to stay close to its position in CV space. The calculation has two stages:

1. **String optimisation.** Every node feels the free energy gradient and moves downhill, while the string is continuously re-parametrised so that nodes stay equally spaced. The force constants of the restraints adapt on the fly, and neighbouring replicas attempt exchanges (replica exchange) to improve sampling. The string converges to the MFEP. Here the two end nodes are kept fixed at the reactant and product states (`fix_ends = .true.`).
2. **PMF stage.** Once the string is converged, a single **path collective variable `s`** is defined as the progress along the string (units of amu<sup>1/2</sup> Å, because CVs are mass-weighted). Umbrella sampling along `s`, using the converged nodes as windows, gives the **potential of mean force (PMF)**. ASM integrates it on the fly with umbrella integration; here the final PMF is obtained with WHAM (Section 5.5).

In this calculation: 7 CVs, 90 nodes, DFTB3/MM, 1 fs time step, 300 K.

| Stage | Steps per node | Time per node |
|---|---|---|
| Preparation (pull each node from its initial structure to its guess position) | 2 000 | 2 ps |
| String optimisation | 26 100 | 26.1 ps |
| PMF stage (umbrella sampling along `s`) | 71 900 | 71.9 ps |
| **Total** (90 nodes ≈ 9.0 ns of DFTB3/MM) | 100 000 | 100 ps |

Each replica ran on one CPU core at ~2.5 s per step, i.e. about 2.9 days of wall time on 90 cores.

---

## 3. Setting up the calculation

An ASM calculation needs three groups of files:

1. **Structures and topology** — initial coordinates and `.prmtop`.
2. **String definition** — the CVs, the number of nodes and an initial guess of the path.
3. **Control files** — the MD input of each replica (with the `&asm` namelist) and the files that launch them.

### 3.1 Structures and topology

| File | Description |
|---|---|
| `setup/ZikaNS3h-ssRNA-ATP-protonmassedited.prmtop` | Topology. The mass of the transferred proton (atom 53453) is changed to 2.0 amu (deuterium). |
| `setup/initial_structures/reactant_qmmm_eq.rst7` | Reactant state (ATP + H₂O) after 50 ps of DFTB3/MM MD. |
| `setup/initial_structures/product_qmmm_eq.rst7` | Product state (ADP + H₂PO₄⁻) after 50 ps of DFTB3/MM MD. |
| `setup/qmmm_region.pdb` | The QM region as written by sander (125 QM atoms + 5 link atoms). |

> **Practical tip: deuterate the transferred proton.** Fast O–H vibrations make the string noisy during optimisation and complicate sampling in the PMF stage. Doubling the mass of the proton that is transferred slows them down, and does not change the free energy (it is a thermodynamic property). With ParmEd:
>
> ```
> parmed system.prmtop
> > change MASS @53453 2.0
> > outparm system_mod.prmtop
> ```

**Reactant and product equilibration.** Start from **two** equilibrated structures, one for reactants and one for products, coming from unbiased QM/MM MD (50–100 ps) with the same QM region and settings as the string (Section 3.5, without `asm`). Here each state was run for 50 ps of DFTB3/MM MD (NVT, 300 K). Both structures are used twice:

* as **initial structures** of the nodes: `in.sh` starts the first half of the nodes from the reactant and the second half from the product (Section 3.6), so that every node starts close to its position on the guess;
* to build the **end points of the guess**: the average CV values over the last 40 ps of each equilibration (Section 3.4).

> **Note on the data in this repository.** The results distributed here were obtained with all 90 nodes started from a single structure, the classical-MD equilibrated reactant (the `INPCRD` line of `example_replica/3.out`). The setup in `setup/` starts half of the nodes from the reactant and half from the product, which is the recommended protocol: the preparation stage then has shorter distances to cover. The guess, CVs, MD settings and ASM options are exactly those of the run.

> **Watch the product equilibration.** During the unbiased MD of the product the H₂PO₄⁻ keeps its proton (CV6 ≈ 1.0 Å), but the hydrogen bond between Glu286 and that proton opens within the first 5 ps (CV1 from ~1.7 to 2.6–3.1 Å). The averaged product end point therefore has CV1 = 2.80 Å. Always check the CV time series of the equilibrations before averaging them.

### 3.2 The QM region

The QM region (charge 0) contains the full ATP molecule, Mg²⁺ and its three water ligands, the nucleophilic water, and the side chains of Lys200, Thr201, Glu286, Arg459 and Arg462. It is treated with **DFTB3** and the **3OB-OPhyd** parameter set, optimised for phosphate hydrolysis. Long-range QM/MM electrostatics use PME. Its definition, from `setup/template`:

```
&qmmm
  qmmask    = '@479-494, 501-508, 1893-1901, 4548-4565, 4598-4615, 7074-7117, 53451-53453, 7542-7550',
  qmcharge  = 0,
  qmshake   = 0,
  qm_theory = 'DFTB3',
  dftb_slko_path = '/path/to/dftb3_par_OPhyd',
  qm_ewald  = 1,
  qm_pme    = 1,
  writepdb  = 1,
  qmcut     = 10.0
/
```

| Atoms | Group |
|---|---|
| 479–494, 501–508 | side chains of Lys200 and Thr201 |
| 1893–1901 | side chain of Glu286 |
| 4548–4565, 4598–4615 | side chains of Arg459 and Arg462 |
| 7074–7117 | ATP + Mg²⁺ |
| 53451–53453 | nucleophilic water |
| 7542–7550 | three water molecules bound to Mg²⁺ |

> **Amber 24 details.** `qm_theory` must be quoted (`'DFTB3'`); sander stops with "Cannot match namelist object name dftb3" otherwise. The parameter folder must contain the Slater–Koster files of **every** pair of elements in the QM region (C, H, N, O, P, Mg), including `H-N.skf` and `N-P.skf`.

### 3.3 Collective variables (`setup/CVs`)

The CV file starts with the number of CVs, followed by one `$COLVAR` block per CV. The available types are `BOND`, `ANGLE`, `DIHEDRAL` and `PPLANE`. The optional `box` keyword limits the range a CV can explore (here CV3 is kept between 1.0 and 3.5 Å).

```
7
$COLVAR
COLVAR_type = "BOND"
atoms = 1900, 53453     ! CV1: GLU119@OE1 (Glu286) - WAT15896@H2 (nucleophilic water)
$END

$COLVAR
COLVAR_type = "BOND"
atoms = 53453, 53451     ! CV2: WAT15896@H2 - WAT15896@O
$END

$COLVAR
COLVAR_type = "BOND"
atoms = 53451, 7075     ! CV3: WAT15896@O - ATP451@PG
box = 1.0, 3.5
$END

$COLVAR
COLVAR_type = "BOND"
atoms = 7075, 7078     ! CV4: ATP451@PG - ATP451@O3B
$END

$COLVAR
COLVAR_type = "BOND"
atoms = 7117, 7077    ! CV5: MG452 - ATP451@O3G
$END

$COLVAR
COLVAR_type = "BOND"
atoms = 53453, 7077    ! CV6: WAT15896@H2 - ATP451@O3G
$END

$COLVAR
COLVAR_type = "PPLANE"
atoms = 7075, 7074, 7076, 7077   ! CV7: ATP451@PG vs plane of O1G, O2G, O3G (P-gamma inversion)
$END
```

| CV | Type | Atoms | Names in the topology | Describes |
|---|---|---|---|---|
| CV1 | BOND | 1900, 53453 | GLU119@OE1 – WAT15896@H2 | proton transfer to the base (Glu286) |
| CV2 | BOND | 53453, 53451 | WAT15896@H2 – WAT15896@O | O–H bond of the nucleophilic water |
| CV3 | BOND | 53451, 7075 | WAT15896@O – ATP451@PG | nucleophilic attack |
| CV4 | BOND | 7075, 7078 | ATP451@PG – ATP451@O3B | Pγ–Oβγ bond cleavage |
| CV5 | BOND | 7117, 7077 | MG452 – ATP451@O3G | Mg²⁺ coordination of the γ-phosphate |
| CV6 | BOND | 53453, 7077 | WAT15896@H2 – ATP451@O3G | proton transfer to the γ-phosphate |
| CV7 | PPLANE | 7075, 7074, 7076, 7077 | ATP451@PG vs plane of O1G, O2G, O3G | Pγ pyramidalization (umbrella inversion) |

<p align="center"><img src="figures/cv_definition.png" width="900"></p>

**Figure 2.** The seven collective variables on a reactant structure. Dashed lines are distances between non-bonded atoms; CV2 and CV4 are covalent bonds at the reactant state and are highlighted in their colour. The violet triangle is the plane of the three γ-oxygens used by the PPLANE coordinate (CV7). Rendered with PyMOL.

<p align="center"><img src="figures/cv_scheme_2d.png" width="640"></p>

**Figure 3.** The same CVs as a 2D scheme (O<sub>1</sub> = O3G, the γ-oxygen bound to Mg²⁺). *From the ASM workshop presentation; the colours differ from Figure 2.*

### 3.4 The initial guess (`setup/guess`)

The guess gives a rough path as a few points in CV space. The first line is the number of points; then each row is a point and each column a CV, in the order of the `CVs` file. ASM interpolates it onto the 90 nodes (the result is `results/0.string`).

```
4
  1.85764e+00  9.84203e-01  3.08760e+00  1.75302e+00  2.07201e+00  2.64400e+00 -3.25249e-01
  1.56000e+00  9.80000e-01  2.50000e+00  2.50000e+00  2.06000e+00  2.52000e+00  0.00000e+00
  9.80000e-01  2.00000e+00  1.66000e+00  3.50000e+00  2.07000e+00  2.00000e+00  4.00000e-01
  2.80374e+00  2.35915e+00  1.65121e+00  3.26451e+00  2.30259e+00  1.01513e+00  3.73386e-01
```

| Point | Chemical meaning |
|---|---|
| 1 | reactants: average CVs of the reactant DFTB3/MM equilibration (10–50 ps) |
| 2 | Pγ–Oβγ broken and water approaching a planar PO₃ (CV7 = 0): metaphosphate-like |
| 3 | proton on Glu286 (CV1 = 0.98), Ow–Pγ formed: ADP + HPO₄²⁻ + GluH |
| 4 | products: average CVs of the product DFTB3/MM equilibration (10–50 ps): ADP + H₂PO₄⁻, Glu286 deprotonated |

Because the ends are fixed (`fix_ends = .true.`), the first and last points are exactly where the string starts and ends, so they must be good representatives of the reactant and product basins. `scripts/trj_to_cvs.py` computes the CVs of every frame of a trajectory and their average (frames 101–500 = 10–50 ps, one frame every 100 fs):

```bash
python scripts/trj_to_cvs.py setup/CVs product_md.nc setup/ZikaNS3h-ssRNA-ATP-protonmassedited.prmtop 101 500 | tail -1
#  2.80374e+00  2.35915e+00  1.65121e+00  3.26451e+00  2.30259e+00  1.01513e+00  3.73386e-01
```

The two intermediate points are written by hand from chemical intuition; the string optimisation corrects them.

> **Practical tip.** After launching, plot `results/0.string` (the guess interpolated on the nodes) to check that the guess is what you meant.

### 3.5 MD input of each replica (`setup/template` and `setup/restr`)

In Amber 24 the string is switched on with `asm = 1` in `&cntrl`, and its options go in an `&asm` namelist of the same MD input. All replicas share this input, except the random seed `ig` (the `XXXXX` placeholder):

```
QM/MM ASM string
&cntrl
  imin      = 0,        ! molecular dynamics (no minimization)
  ntf       = 1,        ! all bonded interactions are computed (needed with ntc = 1)
  ntc       = 1,        ! no SHAKE: X-H bonds must be free to break (proton transfers)
  temp0     = 300.0,    ! target temperature (K)
  tempi     = 300.0,    ! initial temperature (K): velocities assigned at random
  ntt       = 3,        ! Langevin thermostat
  ntx       = 1,        ! read coordinates only (no velocities) from the -c file
  ntb       = 1,        ! periodic boundary conditions at constant volume
  cut       = 10.0,     ! non-bonded cutoff (Angstrom)
  dx0       = 0.001,    ! initial step of a minimization (not used in MD)
  gamma_ln  = 5.0,      ! Langevin collision frequency (ps^-1)
  nstlim    = 2000000,  ! maximum number of steps; the run is stopped by hand
  dt        = 0.001,    ! time step (ps) = 1 fs
  ntpr      = 100,      ! energies written to mdout/mdinfo every 100 steps
  ntwx      = 100,      ! coordinates written to the trajectory every 100 steps
  ntwr      = 100,      ! restart file written every 100 steps
  ntxo      = 1,        ! ASCII (formatted) restart file
  ifqnt     = 1,        ! QM/MM calculation (&qmmm namelist)
  nmropt    = 1,        ! read the restraints of the DISANG file
  asm       = 1,        ! Adaptive String Method (&asm namelist)
  ig        = XXXXX     ! random seed, replaced by in.sh
/
&qmmm
  ... (see 3.2)
/
&asm
  dir               = 'results',  ! folder where all ASM output is written
  CV_file           = 'CVs',      ! definition of the collective variables
  guess_file        = 'guess',    ! initial guess of the path
  fix_ends          = .true.,     ! the end nodes stay at the first and last points of the guess
  preparation_steps = 2000,       ! steps to pull each node to its position on the guess
  z_bias            = .true.,     ! keep the restraint on the distance from the path in the PMF stage
  dump_pathCV_def   = .true.,     ! write the path-CV definition (pathCV.def) when the string is stopped
/
&wt type='END' /
DISANG=restr
```

| `&asm` keyword | Meaning |
|---|---|
| `dir` | folder where all ASM output is written |
| `CV_file` | file with the CV definitions (Section 3.3) |
| `guess_file` | file with the initial guess of the path (Section 3.4) |
| `fix_ends` | `.true.` (the default) keeps the end nodes at the first and last guess points; `.false.` lets them relax to the nearest minima, useful when only one end state is known |
| `preparation_steps` | MD steps used to pull each node from its initial structure to its position on the guess (2000 steps = 2 ps) |
| `z_bias` | `.true.` keeps, in the PMF stage, the wall on `z`, the distance from the path, so that the system stays close to the string |
| `dump_pathCV_def` | writes `pathCV.def`, the complete definition of the path CV, when the string is stopped. It is needed to restart the PMF stage with exactly the same path (`read_pathCV_def`, Section 6) |

The other options keep their defaults here: replica exchange every 50 steps (`REX_period`), output every 100 steps (`output_period`) and preliminary PMFs every 2000 steps (`buffer_size`). See the ASM section of the Amber 24 manual for the complete list (`only_PMF`, `read_pathCV_def`, ...).

`setup/restr` adds flat-bottom restraints that keep the three water molecules in the Mg²⁺ coordination sphere: no force below 2.4 Å and a wall of 30 kcal mol⁻¹ Å⁻² above it.

```
&rst
iat = 7117, 7542              !Restrain to keep coordination sphere of Mg
r1 = 1.0, r2=2.0, r3=2.4, r4=10.0,
rk2=0,rk3=30,
/
(same for atoms 7545 and 7548)
```

> **Why the walls?** In early attempts some Mg²⁺-bound waters drifted away or lost protons, which destabilised the whole active site and made nodes "explode". An upper wall on the Mg–O distances fixes it without biasing the reaction.

> **Keep paths short.** sander truncates the file name after `DISANG=` at 80 characters. Use relative paths, as here.

### 3.6 Launch files (`setup/in.sh`, `setup/group_file`, `setup/string.cmd`)

`in.sh` writes one input per node (`1.in` … `90.in`, each with its own random seed) and the groupfile, with one sander command line per node. Nodes 1–45 start from the reactant structure and nodes 46–90 from the product structure:

```bash
#!/bin/bash
# Writes one MD input per string node (1.in ... N.in, each with a random seed)
# and the groupfile with one sander command line per node.
# Nodes 1..N/2 start from the reactant structure, nodes N/2+1..N from the product.
N=90
top=ZikaNS3h-ssRNA-ATP-protonmassedited.prmtop
reac=initial_structures/reactant_qmmm_eq.rst7
prod=initial_structures/product_qmmm_eq.rst7

rm -f group_file
for i in $(seq 1 $N); do
    sed "s/XXXXX/$RANDOM/" template > $i.in
    if [ $i -le $((N/2)) ]; then crd=$reac; else crd=$prod; fi
    echo "-O -rem 0 -i $i.in -o $i.out -p $top -c $crd -r $i.rst -x $i.nc -inf $i.mdinfo" >> group_file
done
```

`-rem 0` tells sander's multisander mode that the replicas do not run sander's own replica exchange (ASM does its own exchanges between neighbouring nodes).

`string.cmd` is the SLURM script: one MPI task (one core) per node.

```bash
#!/bin/bash
#SBATCH --job-name=asm_dftb3
#SBATCH --ntasks=90              # one MPI task per string node
#SBATCH --cpus-per-task=1

module load amber/24             # Amber 24: the Adaptive String Method is part of sander
ulimit -s unlimited

mkdir -p results                 # ASM output folder (dir in the &asm namelist)
bash in.sh
srun sander.MPI -ng 90 -groupfile group_file
```

To run it, copy `setup/` to your cluster, set `dftb_slko_path` in `template` to your copy of the 3OB-OPhyd parameters, adapt the `#SBATCH` and `module` lines and `sbatch string.cmd`.

---

## 4. Running and monitoring

When the job starts, each `N.out` prints a string header (see `example_replica/3.out`):

```
---String method------------------
   Number of CVs                  7
   Number of nodes               90
   Node                           3
----------------------------------
```

During the first 2000 steps (preparation) `results/` stays almost empty. Then ASM writes, every 100 steps, a new `results/<step>.string`, and every 2000 steps (`buffer_size`) a preliminary `results/<step>.PMF`.

`scripts/check_run.sh` summarises the state of a run (number of CVs and nodes, `vlimit exceeded` warnings, last string and PMF files, last RMSD):

```bash
cd /path/to/run && bash /path/to/scripts/check_run.sh 90
```

A `vlimit exceeded` warning means that atoms are moving too fast: that replica is about to explode.

**Stopping the string optimisation.** When the string has converged (Section 5.1), create a file named `STOP_STRING` **in the results folder** (`results/STOP_STRING`). It contains the interval of steps (first and last) over which the string and the force constants are averaged, for example the last few ps of the optimisation. In this run:

```
21000
26000
```

ASM then writes the averaged string (`0_final.string`, `0_final_CV.string`), the window parameters (`final_parameters.dat`) and the path-CV definition (`pathCV.def`, in the run folder; a copy is in `results/` here), and switches to the PMF stage, whose files carry the suffix `_final` (`<node>_final.dat`, `<step>_final.PMF`, `plot_final.REX`, ...).

**Stopping the PMF stage.** The PMF stage runs until `nstlim` or until the job is cancelled. Here it was stopped after 71.9 ps per window, when the PMF from the first and the second half of the sampling agreed (Section 5.5).

---

## 5. Analysis and results

Every plot can be made with a one-line gnuplot command (handy on the cluster) or with the Python scripts in `scripts/`, which produce the figures shown here. Run the Python scripts from anywhere; by default they read `results/` and `wham/` and write into `figures/`.

### 5.1 Convergence of the string (`convergence.dat`)

Two columns: step and RMSD (amu<sup>1/2</sup> Å) between the current string and its previous states.

```gnuplot
gnuplot> p 'results/convergence.dat' u 1:2 w l lw 2
```

```bash
python scripts/plot_convergence.py
```

<p align="center"><img src="figures/convergence.png" width="560"></p>

**Figure 4.** String RMSD along the optimisation. It drops quickly in the first 2–3 ps, slowly decreases while the string settles, first drops below 0.1 amu<sup>1/2</sup> Å at ~22.5 ps and stays around or below it until the end (0.078 on average over the last 2 ps). The string optimisation was stopped at 26.1 ps. The last point is always zero because the RMSD is measured against the final string.

We consider the string converged when the RMSD stays below ~0.1 amu<sup>1/2</sup> Å for 1.5–2 ps.

### 5.2 Evolution of the string (`<step>.string`)

Each `<step>.string` file has one row per node and one column per CV. Plotting several of them on top of each other shows how the path moves:

```gnuplot
gnuplot> p for [i=21000:26000:100] for [j=1:7] 'results/'.i.'.string' u j w l notitle
```

```bash
python scripts/plot_string_evolution.py --every 2500
```

<p align="center"><img src="figures/string_evolution.png" width="900"></p>

**Figure 5.** Each panel is one CV along the 90 nodes. Dashed grey: initial guess (`0.string`). Blue: snapshots every 2.5 ps (light to dark = early to late). Black: converged string (`0_final_CV.string`). The end nodes do not move (fixed ends). The biggest corrections to the guess are in the timing of the proton transfers (CV1, CV2, CV6): the proton moves to Glu286 later than guessed (around node 45), and goes on to the γ-phosphate later as well (around node 70). The Pγ–Oβγ distance (CV4) never reaches the 3.5 Å of the guess.

### 5.3 Node positions, force constants and replica exchange

| File | Content |
|---|---|
| `node_positions.dat` | one row per output step, one column per node: position of each node along the path, scaled to [0, 1] |
| `force_constants.dat` | same layout: adaptive force constant of each node |
| `final_parameters.dat` | final `s` position and force constant of every node (used as umbrella windows) |
| `plot.REX`, `plot_final.REX` | step + one column per replica: the node each replica is on (string / PMF stage) |
| `histogram.REX`, `histogram_final.REX` | accepted exchanges between each pair of neighbouring nodes |
| `exchanges.REX`, `exchanges_final.REX` | log of the exchange attempts |

```gnuplot
gnuplot> p for [i=1:90] 'results/node_positions.dat' u i w l notitle
gnuplot> p for [i=2:91] 'results/plot_final.REX' u 1:i w l notitle
```

```bash
python scripts/plot_nodes_and_rex.py              # PMF-stage replica exchange
python scripts/plot_nodes_and_rex.py --stage string
```

<p align="center"><img src="figures/nodes_and_rex.png" width="900"></p>

**Figure 6.** Top left: node positions stay parallel and equally spaced, so 90 nodes are enough to describe this path (erratic positions, or several nodes collapsing on the same place, would mean too few nodes). Top right: the force constants start at ~130–175 and settle at 55–145 kcal mol⁻¹ amu⁻¹ Å⁻² (median 84) as they adapt to the local curvature of the free energy (the averaged values used for the umbrella windows, in `final_parameters.dat`, range from 71 to 158). Bottom left: during the PMF stage each replica random-walks along a stretch of the string (four replicas highlighted). Bottom right: all neighbouring pairs exchange regularly (about 95–210 accepted exchanges per pair), with no bottleneck along the path.

### 5.4 Sorting the final structures

Because of replica exchange, replica *i* does not end on node *i*. The last line of `plot.REX` (or `plot_final.REX`) tells which node each replica occupies. `scripts/sort_structures.py` copies `<replica>.rst` to `sorted/<node>.rst`:

```bash
cd /path/to/run
python /path/to/scripts/sort_structures.py --rex results/plot_final.REX
```

The node structures distributed with this repository (see Section 7) were sorted in this way at the end of the PMF stage (100 ps). `scripts/extract_structures.py` checks the sorting by computing the 7 CVs of every `sorted/<node>.rst` and finding the closest node of the converged string. It also writes active-site PDB files of the stationary points and a multi-model PDB of the whole path:

```bash
python scripts/extract_structures.py --sorted /path/to/sorted
```

For these structures the closest node is always within 2 nodes of the expected one (median 1), as expected from thermal fluctuations; see `structures/node_cv_check.dat`. To watch the reaction, open `structures/string_path_active_site.pdb` in VMD, PyMOL or ChimeraX and play the models (model number = node).

### 5.5 The potential of mean force

**The converged path.** When the string optimisation is stopped, ASM averages the string and writes the files that define the path collective variable `s` used from then on:

| File | Content |
|---|---|
| `0_final.string` | averaged string: one row per node, one column per CV (first 90 lines), followed by the inverse metric tensor M⁻¹ of every node (lower triangle, 7 rows per node). M⁻¹ defines the distance in CV space (units amu<sup>1/2</sup> Å) used to measure the progress along the path. |
| `0_final_CV.string` | the same string with the position `s` of each node in the first column |
| `final_parameters.dat` | position `s0` and force constant `K_s` of every node, i.e. the umbrella windows of the PMF stage |
| `pathCV.def` | complete definition of the path CV (written because `dump_pathCV_def = .true.`) |

**Umbrella sampling along `s`.** In the PMF stage the string no longer moves: every node becomes an umbrella-sampling window with a harmonic bias ½K<sub>s</sub>(s − s0)² on the path CV, plus a wall ½K<sub>z</sub>z² (for z > 0) on the distance `z` from the path, which keeps the system close to the string. Each node writes its sampling, one line per MD step, to `results/<node>_final.dat`. In this repository these files are gzipped (`results/<node>_final.dat.gz`, 71 901 steps per window); `gunzip results/*_final.dat.gz` restores the original files. Their format:

| Line / column | Content |
|---|---|
| line 1 | window parameters: `K_s  s0  K_z  z0` (K in kcal mol⁻¹ amu⁻¹ Å⁻², z0 = 0) |
| column 1 | `s`, progress along the path (amu<sup>1/2</sup> Å) |
| column 2 | `z`, distance from the path (amu<sup>1/2</sup> Å) |
| columns 3–9 | instantaneous values of CV1–CV7 |
| columns 10–16 | CV1–CV7 of the node on the string (constant during the PMF stage) |
| columns 17–23 | string-update term of the node (only meaningful while the string moves) |

```bash
zcat results/31_final.dat.gz | head -3       # window of node 31 (TS1)
python scripts/plot_sampling.py              # histograms of s in every window
```

<p align="center"><img src="figures/sampling.png" width="900"></p>

**Figure 7.** Left: distribution of `s` sampled in each of the 90 windows (light to dark = reactants to products). Neighbouring windows overlap all along the path, which is what WHAM and umbrella integration need to join them into a single profile. Right: distance from the path `z` in every window: the system stays close to the string (median ≈ 0.13 amu<sup>1/2</sup> Å) at all points of the reaction.

**WHAM.** The final PMF is obtained with the Weighted Histogram Analysis Method, using the WHAM program of the group, `scripts/wham.f90` (a single Fortran file, no dependencies). It reads every file `<i>.dat` of the current folder (i = 0–1000): the first line holds the force constant and the centre of the window, `K_s  s0` (bias ½K<sub>s</sub>(s − s0)², the ASM convention), and each following line one value of `s`. Bin width 0.1 amu<sup>1/2</sup> Å, T = 300 K and the convergence threshold are set at the top of the source.

1. Compile it once:

   ```bash
   gfortran -O2 -o scripts/wham.exe scripts/wham.f90
   ```

2. Write the input. `scripts/prepare_wham.py` takes `K_s  s0` from the first line of every `results/<node>_final.dat(.gz)` and its first column (`s`, every step):

   ```bash
   python scripts/prepare_wham.py                 # -> wham/1.dat ... wham/90.dat
   ```

   ```
   wham/1.dat:
   0.94016E+02 0.00000E+00          <- K_s  s0
   0.83393E-01                      <- s at every step
   0.93933E-01
   ...
   ```

3. Run it in that folder:

   ```bash
   cd wham && ../scripts/wham.exe > PMF
   ```

`wham/PMF` starts with three comment lines (number of iterations, `#Barrier height` and `#PMF:`), followed by three columns: number of samples in the bin, `s` (bin centre) and PMF (kcal/mol).

```
#converged in  18368 iterations
#Barrier height:           11.2465076014
#PMF:
                 112       -0.2834399993       -0.1939022867
                2694       -0.1834399978        0.1121795028
...
```

> **Where is the zero?** `wham.exe` ignores the first and last 10 bins when it looks for the minimum and the maximum, and puts the zero at the lowest point before the maximum. If the reactant minimum falls in the first 10 bins, the printed barrier is too low. The plotting scripts discard the poorly sampled edge bins (fewer than 500 samples) and put the zero at the reactant minimum (`s` < 1.5); here this gives the same barrier as the printed one, 11.2 kcal/mol.

**Is the PMF converged?** Integrate the first and the second half of the sampling separately (`--first` and `--last` select PMF-stage steps):

```bash
python scripts/prepare_wham.py --out wham/half1 --last 35950
python scripts/prepare_wham.py --out wham/half2 --first 35951
(cd wham/half1 && ../../scripts/wham.exe > PMF); (cd wham/half2 && ../../scripts/wham.exe > PMF)
```

The two halves differ from the full profile by 0.19 and 0.25 kcal/mol (rms) and give TS1 = 11.2 and 11.3 kcal/mol; the largest differences are at the product end (−1.6 and −0.6 kcal/mol; Figure 8). The result does not depend on the bin width either (11.27 kcal/mol with bins of 0.05 or 0.02).

```gnuplot
gnuplot> p 'wham/PMF' u 2:3 w l lw 2
```

**Umbrella integration (ASM).** ASM also computes the PMF itself during the PMF stage, with **umbrella integration** (Kästner & Thiel). Every 2000 steps it takes all the sampling collected so far and, for each window, the mean ⟨s⟩ and variance σ² of `s`. Assuming that the unbiased distribution in each window is Gaussian, the mean force at any point ξ is

$$\frac{\partial A}{\partial s}\bigg|_{\xi} = \frac{RT\,(\xi - \langle s \rangle)}{\sigma^2} - K_s\,(\xi - s_0)$$

The mean forces of all windows are combined, weighted by how much each window samples ξ, and integrated along `s` to give the PMF. The result is written to `results/<step>_final.PMF`. Columns: `s`, number of samples in the bin, population, mean force, its 95 % confidence interval, **PMF** and its 95 % CI. It is a quick way to follow the PMF while the job runs.

```gnuplot
gnuplot> p for [i=20000:70000:20000] 'results/'.i.'_final.PMF' u 1:6 w l lw 2 title ''.i
```

```bash
python scripts/plot_pmf.py                 # x axis: s
python scripts/plot_pmf.py --normalized    # x axis: RC = (s - smin)/(smax - smin), as in the paper
```

<p align="center"><img src="figures/pmf.png" width="900"></p>

**Figure 8.** Left: PMF obtained by ASM with umbrella integration after 20, 40, 60 and 70 ps of sampling per window. Right: WHAM PMF of all the sampling (thick line) and of its two halves (thin lines), and the last umbrella-integration PMF (dashed). Stationary points of the WHAM profile are labelled with their free energy in kcal/mol.

| Point | s (amu<sup>1/2</sup> Å) | ΔG WHAM (kcal/mol) | ΔG umbrella integration, 70 ps (kcal/mol) | Node |
|---|---|---|---|---|
| R | 0.32 | 0.0 | 0.0 | 3 |
| TS1 | 4.32 | **11.2** | 13.3 | 31 |
| INT | 7.12 | 4.0 | 6.0 | 50 |
| TS2 | 9.82 | 6.2 | 10.4 | 70 |
| P | 12.62 | −1.2 | 4.5 | 89 |

In this run the two methods do **not** agree, and the WHAM profile is the one used below:

* The umbrella-integration TS1 is ~2 kcal/mol higher than WHAM's from the start of the PMF stage.
* Between 64 and 66 ps the umbrella-integration profile after s ≈ 6 jumps up by 1.7 kcal/mol. The jump comes from a single bin (s = 6.00), whose mean force changes sign and whose confidence interval doubles. No window changes its mean or width of `s` in those 2 ps.
* The WHAM profile is stable: its two halves agree with it to ~0.2 kcal/mol (rms) and it does not change with the bin width.

The lesson: always integrate the final sampling with WHAM as well, and check convergence with independent blocks of data. Do not rely only on the on-the-fly profile.

**Grossfield's WHAM as an alternative.** The same windows can be integrated with [Grossfield's WHAM](http://membrane.urmc.rochester.edu/?page_id=126), which also gives bootstrap error bars. `prepare_wham.py --grossfield` writes its input (`<i>.dat` with `<sample> <s>`, one sample every 100 steps, and the `meta` file `<i>.dat  s0  K_s`):

```bash
python scripts/prepare_wham.py --grossfield --out wham_grossfield
cd wham_grossfield && wham -0.3 13.1 140 0.000001 300 0 meta PMF 100 1 > out
#                     min  max  bins tolerance T  pad meta output bootstrap-trials seed
```

### 5.6 The reaction mechanism

The CV values along the converged string tell us what happens at each stage of the reaction.

```bash
python scripts/plot_cvs_along_path.py
```

<p align="center"><img src="figures/cvs_along_path.png" width="700"></p>

**Figure 9.** Top: WHAM PMF. Bottom: CV values at each node of the converged string (`0_final_CV.string`). Dotted lines mark the stationary points.

| Point | ΔG (kcal/mol) | CV1 Glu–H | CV2 Ow–H | CV3 Ow–Pγ | CV4 Pγ–Oβγ | CV5 Mg–O3G | CV6 H–O3G | CV7 |
|---|---|---|---|---|---|---|---|---|
| R (node 3) | 0.0 | 1.79 | 0.99 | 3.02 | 1.76 | 2.06 | 2.65 | −0.32 |
| TS1 (node 31) | 11.2 | 1.54 | 1.02 | 2.18 | 2.61 | 2.10 | 2.66 | 0.06 |
| INT (node 50) | 4.0 | 1.00 | 1.68 | 1.71 | 3.11 | 2.08 | 2.54 | 0.31 |
| TS2 (node 70) | 6.2 | 1.24 | 2.37 | 1.66 | 3.29 | 2.20 | 1.24 | 0.35 |
| P (node 89) | −1.2 | 2.72 | 2.36 | 1.65 | 3.25 | 2.30 | 1.01 | 0.37 |

Distances in Å (CV7: signed distance of Pγ from the plane of the γ-oxygens). The active sites of these nodes are in `structures/`.

Reading Figure 9 from left to right:

1. **R → TS1: dissociative phosphoryl transfer.** The Pγ–Oβγ bond breaks first (CV4 goes from 1.76 to 2.6 Å) while the γ-phosphate flattens (CV7 goes from −0.32 Å to ≈0). A shoulder at s ≈ 2.6 (8.6 kcal/mol; Pγ–Oβγ = 2.3 Å, Ow–Pγ = 2.6 Å, CV7 = −0.09 Å) corresponds to a nearly planar, metaphosphate-like PO₃. The barrier top, **TS1 (11.2 kcal/mol)**, is the nucleophilic attack of the water on this metaphosphate (Ow–Pγ = 2.2 Å, Pγ–Oβγ = 2.6 Å, planar PO₃). The water is still intact (O–H = 1.02 Å), with its proton pointing to Glu286 (1.54 Å).
2. **TS1 → INT: activation of the water by Glu286.** Right after TS1, and downhill, the water transfers a proton to Glu286 (CV1 → 1.0 Å, CV2 → 1.7 Å, around s ≈ 5.5) as the Ow–Pγ bond forms (1.71 Å). INT (4.0 kcal/mol) is ADP + HPO₄²⁻ with Glu286 protonated.
3. **INT → TS2: regeneration of the base.** The protonated Glu286 turns its proton towards the γ-phosphate oxygen bound to Mg²⁺ (CV2 grows to 2.4 Å and CV6 drops, plateau at s ≈ 8–9.5) and gives it back to that oxygen at **TS2** (6.2 kcal/mol, 2.2 kcal/mol above INT; CV1 = CV6 = 1.24 Å).
4. **TS2 → P: release of Glu286.** After TS2 the system is ADP + H₂PO₄⁻ with Glu286 still hydrogen-bonded to the new P–OH (CV1 ≈ 1.6–1.9 Å, ~3.5 kcal/mol). The free energy then drops to the product, **P (−1.2 kcal/mol)**, as this hydrogen bond opens (CV1 → 2.7 Å). This is the product state sampled in the unbiased product MD (Section 3.1), and the fixed end of the string keeps it as the end point.

The rate-limiting step is therefore the nucleophilic attack following P–O cleavage, with a DFTB3/MM barrier of 11.2 kcal/mol, and the overall reaction is slightly exergonic (−1.2 kcal/mol) at this level.

**From DFTB3 to DFT.** DFTB3 is fast enough to optimise the string (which takes thousands of steps per node), but not accurate enough for the final barrier. In the paper a DFTB3/MM path and its equilibrated node structures were used as the initial guess and initial structures of a second string at the **B3LYP-D3/6-31G\*/MM** level (with `preparation_steps = 0`). The mechanism is the same (dissociation of Pγ–Oβ, planar metaphosphate, then rate-limiting attack of the water) and the barrier is **13.6 ± 0.7 kcal/mol** (14.1 ± 0.7 with revPBE0-D3), close to the experimental 16.9 kcal/mol for RNA-stimulated hydrolysis.

---

## 6. Troubleshooting and practical tips

**The string converges too slowly or is noisy.**
Give the transferred protons the mass of deuterium (Section 3.1). Check `node_positions.dat`: if nodes cross or bunch together, use more nodes.

**A node "explodes" (the replica crashes).**
Quick fix: sort the latest structures, replace the failed node by the structure of a neighbouring node, and restart the string from the last `<step>.string`. Proper fix: sort the trajectories of each node (`.nc` files, 1 frame every 100 steps here), follow the failed node and find what went wrong; then prevent it with a restraint. In this system, water molecules leaving the Mg²⁺ coordination sphere were the culprit, hence `setup/restr` (Section 3.5).

**No minimum at the reactant or product end of the PMF.**
Check that no CV hits the limit of its `box`; widen it if needed. Check that no restraint is blocking a CV. With fixed ends, make sure the end points of the guess are really the minima: take them from equilibrated QM/MM MD of each state (Section 3.4) and check the CV time series for slow changes such as the Glu286 hydrogen bond in the product. With free ends (`fix_ends = .false.`), push the end points of the guess deeper into the basins.

**Spiky or noisy PMF, or umbrella integration and WHAM disagree.**
Integrate the sampling with WHAM and compare independent blocks of the data (Section 5.5). Check that neighbouring windows overlap (`scripts/plot_sampling.py`) and look at the sampling of every CV in the `<node>_final.dat` files.

**Instabilities during the PMF stage** (the system drifts away from the path).
Rule of thumb: use the middle of the distribution of `force_constants.dat` as the force constant orthogonal to the path and restart the PMF stage only (below).

**Restarting only the PMF stage** (e.g. when the job reaches its wall-time limit).
Sort the last structures by node (Section 5.4) and start every node from its sorted structure (`ntx = 5, irest = 1` to keep the velocities). Keep `0_final.string` and `final_parameters.dat` in `results/` and `pathCV.def` in the run folder, and replace `guess_file`, `fix_ends` and `preparation_steps` in `&asm` by

```
  only_PMF        = .true.,   ! skip the string optimisation
  read_pathCV_def = .true.,   ! exactly the same path CV as before
```

The new `<node>_final.dat` files continue the sampling; join them with the previous ones before running WHAM.

---

## 7. Raw data

The umbrella-sampling data of the PMF stage are part of the repository (`results/<node>_final.dat.gz`, Section 5.5). The other heavy files are attached as compressed archives to the **GitHub Release** of this repository. Extract them in the repository root and they land in the right folder:

| Archive | Content | Size |
|---|---|---|
| `string_stage_sampling.tar.gz` | `results/<node>.dat`: CV samples of the preparation and string optimisation | 0.16 GB |
| `sorted_node_structures.tar.gz` | `sorted/<node>.rst`: full-system structure of every node at the end of the PMF stage (100 ps) | 0.24 GB |
| `replica_md_outputs.tar.gz` | `replicas/<replica>.in/.out/.mdinfo`: sander input and output of every replica | 0.01 GB |

```bash
tar -xzf sorted_node_structures.tar.gz      # creates sorted/<node>.rst
sha256sum -c SHA256SUMS.txt                 # optional integrity check
```

Trajectories (`.nc`) and the data of the reactant and product equilibrations are not included; their final structures are `setup/initial_structures/*.rst7`.

---

## 8. References

- A. García-Martínez, J. J. Ruiz-Pernía, I. Tuñón. Tuning the ZIKV NS3 Helicase Motor Activity through Magnesium Coordination and RNA-Driven Allostery. *J. Am. Chem. Soc.* **2026**, 148, 37154–37166. [doi:10.1021/jacs.6c11584](https://doi.org/10.1021/jacs.6c11584)
- A. García-Martínez, K. Zinovjev, J. J. Ruiz-Pernía, I. Tuñón. Conformational Changes and ATP Hydrolysis in Zika Helicase: The Molecular Basis of a Biomolecular Motor Unveiled by Multiscale Simulations. *J. Am. Chem. Soc.* **2023**, 145, 24809–24819.
- K. Zinovjev, I. Tuñón. Adaptive Finite Temperature String Method in Collective Variables. *J. Phys. Chem. A* **2017**, 121, 9764–9772. [doi:10.1021/acs.jpca.7b10842](https://doi.org/10.1021/acs.jpca.7b10842)
- D. A. Case et al. *Amber 2024 Reference Manual*, section "Adaptive String Method". [ambermd.org](https://ambermd.org)
- C. Ramos, Adaptive String Method tutorial: [carlosramosg.com/string-method](https://carlosramosg.com/string-method)
- M. Gaus, Q. Cui, M. Elstner. DFTB3: Extension of the Self-Consistent-Charge Density-Functional Tight-Binding Method (SCC-DFTB). *J. Chem. Theory Comput.* **2011**, 7, 931–948.
- M. Gaus, X. Lu, M. Elstner, Q. Cui. Parameterization of DFTB3/3OB for Sulfur and Phosphorus for Chemical and Biological Applications. *J. Chem. Theory Comput.* **2014**, 10, 1518–1537.
- S. Kumar, J. M. Rosenberg, D. Bouzida, R. H. Swendsen, P. A. Kollman. The Weighted Histogram Analysis Method for Free-Energy Calculations on Biomolecules. *J. Comput. Chem.* **1992**, 13, 1011–1021.
- J. Kästner, W. Thiel. Bridging the gap between thermodynamic integration and umbrella sampling provides a novel analysis method: "Umbrella integration". *J. Chem. Phys.* **2005**, 123, 144104.
- J. Kästner, W. Thiel. Analysis of the statistical error in umbrella sampling simulations by umbrella integration. *J. Chem. Phys.* **2006**, 124, 234106.
- A. Grossfield. WHAM: the weighted histogram analysis method, version 2.0.11. [membrane.urmc.rochester.edu/?page_id=126](http://membrane.urmc.rochester.edu/?page_id=126)
