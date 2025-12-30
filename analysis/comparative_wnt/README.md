# Comparative analysis of Wnt signaling pathway across early-branching Metazoa

This directory contains resources and scripts for comparing Wnt pathway gene families between the sponge *Aphrocallistes vastus* and ctenophores (e.g., *Mnemiopsis leidyi*).

## Purpose

The Wnt signaling pathway is a key regulatory network involved in animal development and body‑plan patterning. By comparing its composition and evolution in two early‑branching animal lineages—Porifera (sponges) and Ctenophora (comb jellies)—we aim to shed light on the ancestral state of this pathway and its role in early metazoan evolution.

## Planned analyses

1. **Gene family identification** – Orthology assignment of Wnt ligands, Frizzled receptors, intracellular components (β‑catenin, APC, etc.) using existing ortholog clusters and additional searches.
2. **Phylogenetic reconstruction** – Gene trees for each Wnt‑related family to infer duplication/loss events.
3. **Comparative genomics** – Examination of gene structure, conserved domains, and synteny where possible.
4. **Integration with existing data** – Linkage to the `ortholog_clusters` and `differential_gene_expression` results already present in this repository.

## Data sources

- Sponge genome and annotation: from the main repository (assembly, annotation files).
- Ctenophore genome and annotation: will be added from publicly available resources (NCBI, JGI) or contributed by the collaborating lab.

## Directory structure (tentative)

- `data/` – external sequence files, annotation tables.
- `scripts/` – analysis pipelines (Python/R/bash).
- `results/` – output files, trees, tables, figures.
- `docs/` – detailed methods and interpretation.

## Collaboration

This module is proposed as a collaborative effort between the sponge genome team (PalMuc) and a ctenophore genomics lab. Please see the associated issue (#) for discussion and coordination.

---

*This README is a placeholder; the actual analysis will be developed iteratively.*