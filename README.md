# SymbioFilter

**A Hybrid Expert System for Robust Detection of Rare Sequence Signals: A Computational Proof-of-Concept in Host-Dominated Backgrounds**

## Overview
SymbioFilter is a computational framework designed to improve the specificity and stability of rare-signal detection in high-background, host-dominated sequencing datasets. This repository contains the source code, processing scripts, and the machine learning model (XGBoost) used for the proof-of-concept proxy benchmark described in our study.

Due to the lack of absolute ground truth in ultra-low abundance real-world metagenomic samples, the scripts provided here demonstrate the framework's mathematical robustness using a tightly controlled, plasma cfDNA-like proxy environment with synthetic spike-ins.

## Repository Contents
The repository includes modular scripts covering the four main stages of the analytical pipeline:

1. **Synthetic Data Generation & Spike-ins**
   - `bamsurgeon.sh` / `chip_variants_simulate_sample_3.sh`: Scripts for generating synthetic low-frequency gradient datasets by introducing curated rare events into background alignments.

2. **Candidate Signal Detection**
   - `mutect2_array.sh` / `mutect2_arrayDEMO.sh`: SLURM-based batch processing scripts for candidate signal calling against the reference background.

3. **Annotation & Feature Extraction**
   - `vep.sh` / `vepcsvtovcf.py`: Integration with Variant Effect Predictor (VEP) to map positional and functional metadata.

4. **Machine Learning Discrimination & Burden Calculation**
   - `xgboost.ipynb`: The Jupyter Notebook containing the training, evaluation, and application of the XGBoost classifier for background noise discrimination.
   - `calc_tmb.py` / `calc_tmb_array.sh`: Scripts to calculate the final sample-level rare-signal burden (normalized metric) after multi-layer filtering.

## Usage Note
This codebase is provided as a **methodological proof-of-concept**. The current models, region-aware masking resources, and classifier decision boundaries are specifically parameterized for the proxy benchmark (human reference background). Direct application to genuine multi-species metagenomic datasets will require re-training the classifier with domain-specific confounder sets and updating the reference masking layers.
