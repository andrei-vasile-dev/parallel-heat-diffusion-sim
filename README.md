
---

# 🌡️ Parallel Heat Diffusion Simulator (OpenMP)

> **High-performance C application** developed for the **Parallel Programming** course. It simulates the distribution of heat across a 2D surface using the **OpenMP** library for multi-threaded processing.

This project implements a numerical solution for heat transfer, allowing the simulation of thermal conductivity through various materials (conductors, insulators, and heat sources).

---

## 🚀 Main Features

- **Multi-threaded Execution:** Parallelized using OpenMP for high-speed computation.
- **Dynamic Grid Configuration:** Simulation parameters are parsed from an external configuration file.
- **Cell-Type Logic:** Supports four distinct cell behaviors:
    - 🔥 **Heat Sources** (Fixed high temperature).
    - 🧊 **Boundary/Ambient** (Fixed initial temperature).
    - 🧱 **Blocked/Insulators** (No heat transfer).
    - 🌡️ **Normal** (Temperature calculated based on neighbors).
- **Step-by-Step Export:** Saves the matrix state at every time step into the `output/` directory.
- **Performance Profiling:** Precise measurement of initialization time using `omp_get_wtime()`.

---

## 🧩 Simulation Logic

The application uses a 2D grid where each cell's temperature is recalculated at every time step based on its four neighbors (North, South, East, West).

### Cell Types Classification

| Type | Constant | Behavior |
|--------|------------|------------|
| **1** | `TYPE_SOURCE` | Constant temperature ($T_1$). Acts as a heat source. |
| **2** | `TYPE_BLOCKED`| Insulator. Heat does not pass through these cells. |
| **3** | `TYPE_BOUNDARY`| Constant temperature ($T_3$). Acts as the environment. |
| **4** | `TYPE_NORMAL` | Dynamic temperature based on thermal diffusion. |

### The Mathematical Model
The temperature of a **Normal** cell at the next time step is calculated as:
$$T_{next} = (1 - k \cdot p) \cdot T_{current} + p \cdot \sum T_{neighbors}$$
*Where $k$ is the number of active (non-blocked) neighbors and $p$ is the diffusion coefficient.*

---

## ⚡ Parallel Architecture (OpenMP)

The project leverages several OpenMP directives to optimize performance:

- **Work Sharing:** `#pragma omp for` with `collapse(2)` and `schedule(static)` to distribute grid iterations equally among threads.
- **Task Synchronization:** 
    - Implicit barriers at the end of `#pragma omp for` to ensure calculations finish before the "Swap" phase.
    - `#pragma omp single` to ensure that file I/O operations (saving the matrix) are performed by only one thread per step.
- **Memory Efficiency:** Uses a dual-grid approach (`grid` and `next_grid`) to prevent race conditions during simultaneous calculations.

---

## 📂 Configuration File (`data2.txt`)

The simulation is controlled via a structured text file.

**Format:**
- `p`: Thermal diffusion coefficient.
- `t1` / `t3`: Temperatures for sources and boundaries.
- `m`: Matrix dimensions (Rows x Columns).
- `c1`, `c2`, `c3`: Coordinates for Source, Blocked, and Boundary cells.

---

## 💾 Data Persistence & Output

- **Export Format:** Data is saved in the `output/` folder as `out-XXX.txt`.
- **Content:** Each file contains the matrix of temperatures (formatted to 1 decimal place), representing the thermal state at that specific time step.
- **Logging:** The console displays the initial configuration, the grid types, and the time taken for matrix initialization.

---

## 🛠️ Tech Stack

- **Language:** C (Standard C11)
- **Parallel API:** OpenMP
- **Memory Management:** Dynamic 2D Array Allocation
- **Performance Measurement:** `omp_get_wtime`
- **Build Tool:** GCC (with `-fopenmp` flag)

---

## ⚙️ Execution

To compile and run the project:

```bash
# Compilation
gcc -fopenmp heat-transfer-simulation.c -o heat_sim

# Create output directory
mkdir -p output

# Run the simulation
./heat_sim
```

---