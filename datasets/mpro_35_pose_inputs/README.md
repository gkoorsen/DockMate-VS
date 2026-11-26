# Mpro screening: 35 selected docking poses

This dataset contains molecular input files from Gerrit Koorsen's Anathi Mpro
screening study, performed with DockMate-VS. It contains 35 receptor–ligand
entries selected from a screen of 77 compounds against seven structures of
SARS-CoV-2 main protease (Mpro): 5REE, 5RF0, 5RGJ, 7EO7, 7GCO, 7GG8 and 7XAX.
The archived screening summary records 539 compound–structure attempts,
530 completed cases and nine failures.

Download [DockMate-VS_Mpro_35_Pose_Inputs.zip](DockMate-VS_Mpro_35_Pose_Inputs.zip)
and its [SHA-256 checksum](DockMate-VS_Mpro_35_Pose_Inputs.zip.sha256).
The ZIP contains the molecular files, the PoseBusters configuration, this
README, a compound inventory, recorded run settings and per-file checksums.

## Selection and provenance

The screening results already contained the five highest-ranked compounds
per structure for pose-quality assessment. The ranking source was Vinardo
score-only rescoring. Within each selected docking output, DockMate selected
the pose with the lowest original docking score; the selected pose was model
1 in all 35 entries. Docking used the Smina executable with Vina scoring.
All 35 existing entries were retained for this dataset, without filtering
on PoseBusters or interaction-similarity outcomes. This is a score-selected
subset, not a random sample of the complete screen. A compound can appear
against more than one structure.

The archived manifest dates the screening run to 2026-08-15 and identifies
the historical software package as `docking_platform_gui`, version `0.1.0`
(the earlier package name of DockMate-VS). The selected files were taken
from the preserved Mpro screening results used in the later DockMate-VS
walkthrough. Subsequent software releases should not be interpreted as
having generated the original docking outputs.

Prepared ligand SDFs were backfilled after the original docking run and
checked for correspondence with the prepared ligand PDBQT files. They
should not be described as SDF files archived at the time of docking.
Top-pose PDBQT files contain the selected original pose; PDB copies were
derived later for compatibility with tools that read PDB. Receptor PDB
files are the copies used for quality assessment, with atom records checked
against the prepared receptor PDB; receptor PDBQT files are the prepared
docking inputs. The two receptor formats are not byte-identical files.

The public filenames use `docking01` through `docking35`.
`compound_inventory.csv` maps these identifiers to the original compound,
structure, case identifier, screening rank and pose index. No docking or
minimization was performed to construct this distribution archive.

## Recorded settings

| Setting | Value |
|---|---|
| Docking executable | Smina |
| Docking scoring function | Vina |
| Exhaustiveness | 32 |
| Maximum requested poses | 20 |
| Energy range | 3 kcal/mol |
| Box margin | 3 Å |
| Seed | 42 |
| CPU allocation | 9 |
| Configured docking timeout | 1,200 seconds |
| Water handling | Remove all |
| Maximum tautomers / conformers | 5 / 5 |
| Recorded ligand variant mode | `best` |
| Recorded variant selection criterion | `score` |
| Rescoring | Smina, Vinardo score-only |

These values are transcribed from the archived run manifest. This small
input package is not a complete rerun archive: it does not include the
original executable, all generated ligand variants, or the full screen.

## Files

For each of the 35 identifiers, `docking_data/` contains:

- `dockingXX_prepared_ligand.sdf`: prepared ligand chemistry and preparation coordinates.
- `dockingXX_prepared_ligand.pdbqt`: prepared ligand docking input.
- `dockingXX_top_pose.pdbqt`: selected docked pose in the original docking format.
- `dockingXX_top_pose.pdb`: PDB representation of the selected docked pose.
- `dockingXX_receptor.pdbqt`: prepared receptor docking input.
- `dockingXX_receptor.pdb`: receptor PDB used for quality assessment.

This gives 210 molecular files, plus `posebusters_dock.yml`, which specifies
the 22 selected PoseBusters checks. Validation results, expected answers,
reference-solution code and verifier code are not included.

## Integrity

Before extracting, verify the archive with:

```sh
shasum -a 256 -c DockMate-VS_Mpro_35_Pose_Inputs.zip.sha256
```

After extracting, enter `DockMate-VS_Mpro_35_Pose_Inputs/` and verify its
contents with:

```sh
shasum -a 256 -c SHA256SUMS.txt
```

The molecular files and configuration in this archive are byte-for-byte
copies of the packaged dataset; checksums identify the exact files.

Software source: https://github.com/gkoorsen/DockMate-VS
