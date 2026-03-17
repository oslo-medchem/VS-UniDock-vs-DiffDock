# Single-Ligand Redocking Results v2

FUI (C43) into FPR2 (PDB 7T6S, chain R)

## RMSD Table

| Engine | Protocol | RMSD (Å) | Success | Notes |
|--------|---------|---------|---------|-------|
| Vina | Naive | 0.220 | YES |  |
| Vina | Skill | 0.390 | YES |  |
| Uni-Dock | Naive | 5.177 | NO |  |
| Uni-Dock | Skill | 5.682 | NO |  |
| DiffDock | Naive | 23.445 | NO | confidence=-0.86 |
| DiffDock | Skill | 28.673 | NO | confidence=-0.92 |

Threshold: RMSD < 2.0 Å = successful redocking
