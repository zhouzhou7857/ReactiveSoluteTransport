# ReactiveSoluteTransport — V2

`ReactiveSoluteTransport` is a C++ code for simulating solute transport and aperture evolution in two-dimensional discrete fracture networks (DFNs). The V2 branch focuses on DFN-based particle tracking, flow computation, matrix diffusion/transfer, and geometry update through fracture-aperture modification.

The code is designed for research on reactive transport in fractured porous media, especially cases where solute migration is controlled by fracture-network connectivity, hydraulic gradients, particle pathways, and fracture aperture evolution.

---

## Main features

- Two-dimensional discrete fracture network representation
- File-based DFN geometry input
- Flow computation inside connected fracture networks
- Backbone extraction based on hydraulic connectivity
- Particle-tracking transport simulation
- Matrix diffusion / transfer option
- Breakthrough curve calculation using particle arrival times
- Fracture aperture update over reaction time steps
- Output of initial, final, and time-dependent DFN states
- Particle-position snapshots for transport visualization

---

## Repository structure

```text
ReactiveSoluteTransport/
├── Code/
│   ├── src/
│   │   ├── PERFORM.cpp
│   │   ├── Domain_Definition/
│   │   ├── Flow/
│   │   ├── Transport/
│   │   ├── Chemistry/
│   │   ├── Input_Output/
│   │   ├── Utilitaries/
│   │   ├── RngStream/
│   │   └── Visualisation/
│   └── Debug/
│       ├── makefile
│       ├── objects.mk
│       └── ...
├── Input/
│   ├── File_names.txt
│   ├── Domain_files/
│   ├── Simulation_files/
│   └── DFN_files/
├── Output/
└── README.md

---

## Main algorithm

The V2 branch follows a coupled DFN particle-tracking and aperture-update workflow. The model first computes the hydraulic field in the connected DFN backbone, then transports particles through the fracture network, and finally updates fracture aperture according to the local particle passage history during each reaction time step.

The main algorithm can be summarized as:

```text
1. Read input files
   - Domain parameters
   - Simulation parameters
   - DFN geometry

2. Build the DFN mesh
   - Read fracture segments
   - Assign aperture to each fracture segment
   - Build node and fracture connectivity

3. Compute the flow field
   - Apply hydraulic head boundary conditions
   - Compute fracture velocities
   - Remove disconnected or inactive parts through backbone extraction

4. Inject particles
   - Particles are injected from the inlet boundary
   - Injection can be uniform, localized, or flux-weighted
   - Each particle stores its position, current fracture segment, injection time, and travel history

5. Particle tracking
   - Particles move along fracture segments by advection
   - Matrix diffusion / transfer can be included
   - Particle travel time and segment residence information are recorded

6. Chemistry / aperture update
   - During each reaction time step, the code counts the effective number of particles passing through each fracture segment
   - The local aperture is updated according to an empirical reaction law
ratio = min(1, Nb / Nt)
b_new = b_old - K_REACTION * t * ratio
   - Aperture changes modify the DFN geometry and flow properties


7. Flow-field update
   - After aperture modification, the flow field is recomputed
   - Segments with zero or very small aperture can be removed from the active network
   - Particle locations are reassigned if the network topology changes

8. Output
   - Breakthrough curves
   - Particle-position snapshots
   - Initial and updated DFN geometry
   - Aperture-change files
