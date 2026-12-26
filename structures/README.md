# Experimental structure provenance

`manifest.json` lists the original RCSB download URL and the checksum of every PDB
used in the baseline. Exact copies are in the QM archival package; MD snapshots
are in the MD package. These large text files are not versioned in ordinary Git.
RCSB entries can change, so use the archived copy for exact reproduction and
compare checksums if downloading again.

Human ALDH5A1 anchors: 2W8N, 2W8O, 2W8P, 2W8Q and 2W8R.
Human ALDH2 donor structures include 1O01 and 1O04; their nicotinamide positions
are transferred models, not observed ALDH5A1 cofactor geometry.

The small `NAD_from_*.pdb` files retained here are explicitly modelled placements.
Original structures are credited to their depositors; see `evidence/README.md`.
