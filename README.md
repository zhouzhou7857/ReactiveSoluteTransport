# ReactiveSoluteTransport (V2)

C++ simulation code for **reactive solute transport in fractured porous media** using a discrete fracture network (DFN), flow computation, backbone extraction, particle transport, and aperture update.

---

## 1) Repository layout

- `Code/src/` — active source code (main entry: `PERFORM.cpp`)
- `Code/Debug/` — Eclipse-generated Linux build directory (`makefile`, executable target)
- `Input/` — runtime input files
  - `Input/File_names.txt` — selects active Domain / Simulation / DFN files
  - `Input/Domain_files/` — domain size, matrix properties, boundary heads
  - `Input/Simulation_files/` — transport and coupling controls
  - `Input/DFN_files/` — DFN file inputs
- `Output/` — simulation outputs (CDF/PDF, DFN snapshots, particle snapshots, etc.)
- `Code_Update_Log.txt` — project/module-level documentation log

---

## 2) Main workflow (V2)

The executable (`Code/src/PERFORM.cpp`) performs:

1. Read input file names from `Input/File_names.txt`
2. Read domain and simulation parameters (`Parameters`)
3. Load DFN from file (`generation option = file`)
4. Compute flow and extract connected backbone
5. Run particle transport with matrix diffusion and transfer
6. Update fracture aperture over reaction time steps
7. Write results to `Output/`

---

## 3) Input configuration

### 3.1 Active run selection

`Input/File_names.txt` contains three lines (in order):

1. Domain file name (from `Input/Domain_files/`)
2. Simulation file name (from `Input/Simulation_files/`)
3. DFN file name (from `Input/DFN_files/`)

Current default in this branch:

- `Domain1.txt`
- `Simulation.txt`
- `DFN_newformat_17.txt`

### 3.2 Domain file

Current active file example: `Input/Domain_files/Domain1.txt`  
Parameter descriptions are documented in `Input/Domain_files/Domain_Description.txt`.

- Domain size `(Lx, Ly)` [m]
- Matrix diffusion coefficient and porosity
- Left/right hydraulic head

### 3.3 Simulation file

Current active file example: `Input/Simulation_files/Simulation.txt`  
Parameter descriptions are documented in `Input/Simulation_files/Simulation_Description.txt`.

- `nb_part`
- `proba_transfer` (used with finite matrix option)
- `simu_option` (`0/1 = infinite/finite matrix`)
- `t_min`, `t_max`, `Nt`
- `seed_simu`
- `t_injection`
- `output_interval`
- `reaction_dt`

### 3.4 DFN file

Current active file example: `Input/DFN_files/DFN_newformat_17.txt`  
Format descriptions are documented in `Input/DFN_files/DFN_Description.txt`.

- Generation option (currently file-based)
- Number of fractures
- Per fracture: endpoint coordinates and aperture

---

## 4) Build and run

### Prerequisites

This project uses an Eclipse CDT generated build and expects external scientific libraries configured in `Code/.cproject` / `Code/Debug/makefile`, including:

- CGAL
- SuiteSparse components (UMFPACK, AMD, CHOLMOD, COLAMD, CCOLAMD, CAMD, SuiteSparse_config)
- BLAS
- OpenGL / GLUT
- Boost (thread)
- METIS

### Build (Linux Debug configuration)

```bash
cd Code/Debug
make all
```

### Run

Run from `Code/Debug` so relative paths resolve to `../../Input` and `../../Output`.  
The generated executable target name in this branch is `HeatTransport1D`.

```bash
cd Code/Debug
./HeatTransport1D
```

---

## 5) Main outputs

Core files written to `Output/` include:

- `cdf.txt` — cumulative arrival-time distribution
- `pdf.txt` — arrival-time density
- `DFN.txt` — final DFN with aperture and velocity
- `DFN_init.txt` — initial DFN state
- `DFN_aperture_delta.txt` — aperture change relative to initial DFN
- `DFN_step******.txt` — time-step DFN snapshots
- `particle_positions_t******.csv` — particle position snapshots

---

## 6) Important source modules

- `Code/src/PERFORM.cpp` — program entry / orchestration
- `Code/src/Input_Output/` — parameter reading and result writing
- `Code/src/Domain_Definition/` — domain + DFN geometry/connectivity/backbone
- `Code/src/Flow/` — flow-related routines
- `Code/src/Transport/` — particle tracking and transfer
- `Code/src/Chemistry/` — aperture/reaction coupling
- `Code/src/Utilitaries/` — shared utilities and numerical helpers
- `Code/src/RngStream/` — random stream implementation

---

## 7) Notes for this branch

- This README reflects the current **V2** branch structure and runtime flow.
- In this sandbox environment, `make all` failed due to missing external dependency headers (`CGAL/Cartesian.h`), which indicates required native dependencies must be installed/configured before local build.
