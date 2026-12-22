# Reactor-separator-recycle flowsheet

Mass balance for a process with two reactions, a separator and a recycle stream. I solved it three ways and then tested where the process could actually run.

**Main result:** Excel, MATLAB and my own Gauss-Seidel solver all give the same answer, and **4,600 of 7,100** operating points are physically possible.

---

## The problem

Two reactions take place in the reactor:

- A + B → C
- A + C → D (the product)

Everything unused is partly recycled. The balances, splits, conversion and selectivity give **14 linear equations in 14 unknowns**.

| Input | Value |
|---|---|
| Fresh feed | 100 mol/s A, 150 mol/s B |
| Conversion of A | 70% |
| Selectivity (D to C) | 0.5 |
| Recycled fraction | A 90%, B 90%, C 80%, D 20% |

## Key results

| Method | Largest error in the equations |
|---|---|
| Excel (matrix inverse) | 1.4 × 10⁻¹⁴ |
| MATLAB direct solve | 1.1 × 10⁻¹³ |
| My Gauss-Seidel solver | 6.4 × 10⁻⁹, after 57 iterations |

The process makes **28 mol/s of D** in the product stream.

The solver will still give an answer when the conversion asked for is above 100%, but some flows come out negative. Testing 7,100 combinations shows that limit clearly:

![Feasible region](results/feasibility_map.png)

## Project structure

| File | What it does |
|---|---|
| `src/direct_solution.m` | Builds and solves the 14 equations |
| `src/gauss_seidel_solution.m` | Reduces the problem to two unknowns and solves it by iteration |
| `src/feasibility_map.m` | Tests 7,100 combinations of conversion and selectivity |
| `src/general_solver.m` | Builds the matrix automatically from the reactions, so it can be extended |
| `excel/flowsheet_solver.xlsx` | The Excel version |
| `report/flowsheet_report.pdf` | Full write-up |

Run any script in MATLAB. No toolboxes are needed.

---

Second-year Computers in Chemical Engineering project, University College Dublin, spring 2026.
