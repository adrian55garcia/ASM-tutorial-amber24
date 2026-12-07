# ASM tutorial with Amber 24: ATP hydrolysis in the Zika virus NS3 helicase

Input files, results and a step-by-step tutorial of an **Adaptive String Method (ASM)** QM/MM calculation run with **Amber 24** (sander): the mechanism and free energy profile (PMF) of ATP hydrolysis in the Zika virus NS3 helicase (ZIKV NS3h) with ssRNA bound, at the **DFTB3/MM** level.

The system is the one studied at the B3LYP-D3/MM level in:

> A. García-Martínez, J. J. Ruiz-Pernía, I. Tuñón. *Tuning the ZIKV NS3 Helicase Motor Activity through Magnesium Coordination and RNA-Driven Allostery.* J. Am. Chem. Soc. **2026**, 148, 37154–37166. [doi:10.1021/jacs.6c11584](https://doi.org/10.1021/jacs.6c11584)

**➡️ Start with the [tutorial](TUTORIAL.md).**

<p align="center"><img src="figures/cv_definition.png" width="820"></p>
<p align="center"><img src="figures/cvs_along_path.png" width="620"></p>

https://github.com/user-attachments/assets/4f832a35-6bbf-4d09-8a65-72f500f458bc

**Movie.** ATP hydrolysis in the active site of ZIKV NS3h (DFTB3/MM): Pγ–Oβγ cleavage, nucleophilic attack of the water, and proton transfers through Glu286. [Download](figures/ATP_hydrolysis.mp4)

## At a glance

| | |
|---|---|
| System | ZIKV NS3h + 9-nt ssRNA + ATP·Mg²⁺, 88 448 atoms (AlphaFold3 ternary model) |
| QM region | ATP, Mg²⁺ + 3 waters, nucleophilic water, side chains of Lys200, Thr201, Glu286, Arg459, Arg462 (125 atoms + 5 link atoms) |
| Level | DFTB3 (3OB-OPhyd) / ff14SB + OL3 + TIP3P |
| Code | Amber 24 sander (`asm = 1` + `&asm` namelist) |
| String | 7 CVs, 90 nodes, fixed ends (reactant and product from 50 ps DFTB3/MM MD), 26.1 ps of string optimisation + 71.9 ps of umbrella sampling per node |
| PMF | WHAM (in-house program, `scripts/wham.f90`) |
| Result | dissociative mechanism; rate-limiting nucleophilic attack after Pγ–Oβγ cleavage, ΔG‡ = 11.2 kcal/mol, ΔG = −1.2 kcal/mol (DFTB3/MM) |

## Repository layout

```
├── TUTORIAL.md          the tutorial
├── setup/               inputs: topology, reactant and product structures, CVs, guess, MD template (&asm), restraints, launch scripts
├── example_replica/     input/output of one replica (3.in, 3.out, 3.mdinfo)
├── results/             ASM output: *.string, *.PMF, convergence.dat, node_positions.dat, force_constants.dat, *.REX,
│                        pathCV.def, and the umbrella-sampling data of every window (<node>_final.dat.gz)
├── wham/                WHAM output (PMF) of all the sampling and of its two halves (half1/, half2/)
├── structures/          active-site PDBs of R, TS1, INT, TS2, P and a multi-model PDB of the whole path
├── scripts/             WHAM program (wham.f90), Python/bash scripts that prepare its input and make every figure
└── figures/             figures of the tutorial
```

## Quick start

```bash
git clone https://github.com/adrian55garcia/ASM-tutorial-amber24.git   # ~400 MB
cd ASM-tutorial-amber24
pip install -r requirements.txt        # numpy + matplotlib

# PMF with WHAM
gfortran -O2 -o scripts/wham.exe scripts/wham.f90
python scripts/prepare_wham.py         # wham/<node>.dat from results/<node>_final.dat.gz
(cd wham && ../scripts/wham.exe > PMF)

bash scripts/make_all_figures.sh       # regenerates figures/*.png from results/ and wham/
```

## Raw data

The umbrella-sampling data of all 90 windows are in `results/<node>_final.dat.gz` (format described in [Section 5.5 of the tutorial](TUTORIAL.md#55-the-potential-of-mean-force)). The CV samples of the string optimisation, the full-system node structures and the replica outputs (≈0.4 GB compressed) are attached to the [GitHub Release](../../releases) of this repository; see [Section 7 of the tutorial](TUTORIAL.md#7-raw-data).

## Citation

If you use these files, please cite the paper above and the ASM method:

> K. Zinovjev, I. Tuñón. *Adaptive Finite Temperature String Method in Collective Variables.* J. Phys. Chem. A **2017**, 121, 9764–9772. [doi:10.1021/acs.jpca.7b10842](https://doi.org/10.1021/acs.jpca.7b10842)

## Acknowledgements

The format of this tutorial is inspired by the [ASM tutorial of Carlos Ramos](https://carlosramosg.com/string-method) and the ASM documentation of Kirill Zinovjev in the Amber manual.

## License

Scripts: MIT (see [LICENSE](LICENSE)). Data, figures and text: [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
