# Zebrafish-Seizure-Analysis

MATLAB-based computational pipeline for automated quantitative analysis of behavioural seizure-like events in zebrafish.

**Developed by Güliz Gürel Özcan, PhD**

## Overview

This pipeline processes locomotor activity data exported from the ViewPoint behavioural tracking system.

It integrates automated data processing, fish-level quality control, temporal pattern analysis, data-driven event classification, seizure burden quantification and statistical analysis.

## Pipeline and Execution Order

1. **SeizureMasterConfig_LOCKED_SAFE.m**  
   Defines central analysis parameters and experiment-specific configuration settings.

2. **Patch_seizures_LOCKED_SAFE_FISH_ID_AUDIT.m**  
   Processes behavioural data, detects movement bouts and seizure-like events, and performs fish-level identity and quality-control checks.

3. **ALL_BOUT_TEMPORAL_ECDF_FLEXIBLE_PAIRS_GROUPSAFE.m**  
   Analyses movement bout durations, interbout intervals and empirical cumulative distribution functions (ECDFs) to identify candidate temporal thresholds.

4. **HFB_CLUSTER_DUAL_ACTIVE_FULLSPAN.m**  
   Identifies and classifies clusters of high-frequency behavioural activity using control-derived thresholds.

5. **Merge_HFB_SeizureLike_Clusters_TOTAL_BURDEN_DABEST.m**  
   Integrates fish-level outcomes across datasets, quantifies seizure burden and generates outputs for group comparisons.

6. **Simple_stat_2wayANOVA.m**  
   Performs two-way ANOVA to assess genotype, treatment and interaction effects.

## Input Data

- ViewPoint-exported locomotor activity data (.xlsx)
- MATLAB genotype and fish identification data (.mat)

Experimental datasets are not included in this repository.

## Usage

Place all MATLAB files in the same directory. Complete the user-editable settings in the configuration file and run the analysis scripts in the order listed above. Set the clustering thresholds using the temporal analysis results and matched control data.

## Requirements

- MATLAB
- Statistics and Machine Learning Toolbox
- DABEST for optional estimation plots

Specific MATLAB version compatibility remains to be documented.
