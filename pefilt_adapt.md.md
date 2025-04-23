# Adapter Trimming in fastp

This document provides detailed information about the adapter trimming functionality in fastp, one of its core modules. It describes how adapter trimming works, its parameters, algorithms, and internal constants to facilitate reimplementation in other languages.

## Overview

Adapter trimming removes technical sequences (adapters) introduced during library preparation from sequencing reads. These adapters can interfere with downstream analysis if not removed.

## Implementation

The adapter trimming module in fastp is primarily implemented in `adaptertrimmer.h/cpp`.

### Key Methods

1. `trimByOverlapAnalysis`: Detects and removes adapters in paired-end reads based on overlap analysis
2. `trimBySequence`: Trims a single read based on a specific adapter sequence
3. `trimByMultiSequences`: Trims a read using multiple adapter sequences

## Parameters

### Command Line Options

- `--disable_adapter_trimming` / `-A`: Disable adapter trimming (enabled by default)
- `--adapter_sequence` / `-a`: Adapter sequence for read1 (default: "auto" for auto-detection)
- `--adapter_sequence_r2`: Adapter sequence for read2 (default: "auto")
- `--adapter_fasta`: FASTA file containing adapter sequences to trim
- `--detect_adapter_for_pe`: Enable adapter auto-detection for paired-end reads (disabled by default)

### Overlap Analysis Parameters
- `--overlap_len_require`: Minimum length for detecting overlapped regions (default: 30)
- `--overlap_diff_limit`: Maximum number of mismatched bases allowed (default: 5)
- `--overlap_diff_percent_limit`: Maximum percentage of mismatched bases (default: 20%)

## Algorithms

### Single Adapter Trimming (`trimBySequence`)

Key constants and algorithm details:
- `allowOneMismatchForEach = 8`: Allows one mismatch for every 8 bases in the adapter alignment
- `matchReq = 4`: Minimum matching bases required (increases for longer adapter lists)
- Starting positions search range allows for partial adapter matches at read ends
- Negative starting positions (-4 to -2) account for A-tailing
- Allows more mismatches for longer overlaps
- Trims the read at the position where adapter match starts

### Multiple Adapter Trimming (`trimByMultiSequences`)

- Dynamically adjusts matching requirements based on number of adapters:
  - For >16 adapters: `matchReq = 5`
  - For >256 adapters: `matchReq = 6`
- Tries each adapter sequence against the read
- Records which adapters were trimmed for statistics

### Paired-End Adapter Trimming (`trimByOverlapAnalysis`)

- Uses `OverlapAnalysis::analyze()` to find overlapping regions between read pairs
- When reads overlap with negative offset, this indicates adapter presence
- Identifies and trims adapter sequences beyond the true insert
- More reliable than single-end detection when paired-end data is available

## Hardcoded Default Adapters

The most common default adapters are stored in `knownadapters.h`. Key adapters include:

- Illumina TruSeq Adapter Read 1: `AGATCGGAAGAGCACACGTCTGAACTCCAGTCA`
- Illumina TruSeq Adapter Read 2: `AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT`
- Various vendor-specific adapters (~240 entries in total)

## Auto-Detection

For SE data:
- Analyzes the tails of first ~1M reads 
- Matches against known adapters with permitted mismatches
- Uses heuristics to identify partial adapter matches

For PE data:
- Uses overlap analysis as primary method
- Only performs auto-detection if `--detect_adapter_for_pe` is enabled
- Falls back to single adapter trimming if overlap analysis fails

## Implementation Details

### Starting Position Search
Based on adapter length:
- For adapters ≥16 bases: start = -4
- For adapters ≥12 bases: start = -3
- For adapters ≥8 bases: start = -2

### Mismatch Allowance
- For every 8 bases of overlap, one mismatch is allowed
- Formula: `allowedMismatch = overlapLength / allowOneMismatchForEach`

### Logic Flow
1. For PE data, first attempt overlap analysis
2. If overlap analysis fails or for SE data, use adapter sequence
3. If adapter sequence is "auto", attempt auto-detection
4. If multiple adapter sequences are provided via FASTA, try each one

## Performance Considerations
- Adapter trimming performance is optimized with hardcoded constants
- Overlap analysis is more computationally intensive but generally more accurate
- Auto-detection adds overhead but increases usability by not requiring manual adapter specification