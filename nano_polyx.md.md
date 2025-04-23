# PolyX Trimming in FastPlong

This document describes the PolyX trimming algorithm in FastPlong, its implementation, and parameters. The goal is to provide sufficient detail to allow reimplementation in other languages.

## Overview

PolyX trimming in FastPlong is designed to identify and remove homopolymer runs (repeats of a single nucleotide like AAAAA, TTTTT, etc.) from the 3' end of sequencing reads. These homopolymer tails are common artifacts in many sequencing technologies and can negatively impact downstream analysis.

## Algorithm Description

FastPlong implements PolyX trimming through a specialized algorithm that scans from the 3' end (tail) of reads to identify homopolymer stretches. The algorithm uses a sliding approach with allowed mismatches to accommodate sequencing errors within the homopolymer region.

### Core PolyX Trimming Algorithm

The algorithm is implemented in the `PolyX::trimPolyX()` method in `polyx.cpp`:

```
1. Initialize hardcoded parameters:
   - allowOneMismatchForEach = 8 (allows one mismatch for every 8 bases)
   - maxMismatch = 5 (maximum allowed mismatches)

2. Initialize counters for each nucleotide (A, T, C, G) to track their occurrences

3. Scan the read from 3' end (right to left):
   a. For each position, increment the counter for the corresponding nucleotide
   b. For 'N' bases, increment all nucleotide counters
   c. Calculate allowed mismatches based on current position:
      allowedMismatch = min(maxMismatch, position/allowOneMismatchForEach)
   d. Check if any nucleotide meets homopolymer criteria:
      - For each base (A, T, C, G), check if (position+1 - count[base]) <= allowedMismatch
      - If none meets criteria and position >= allowOneMismatchForEach or position+1 >= compareReq-1, 
        stop scanning

4. If homopolymer detected (position+1 >= compareReq):
   a. Identify which nucleotide has the highest count (the polyX base)
   b. Locate the exact trim position by finding the last occurrence of polyX base
   c. Trim the read by resizing to remove the polyX tail
   d. Update statistics
```

### Key Features of the Algorithm

1. **Mismatch Tolerance**: The algorithm allows for a limited number of mismatches within the homopolymer run, making it robust against sequencing errors. The allowed mismatches scale with the length of the potential homopolymer.

2. **Minimum Length**: Only homopolymer runs meeting a minimum length requirement (`compareReq`) are trimmed.

3. **Base Identification**: The algorithm determines which base constitutes the homopolymer by counting occurrences of each nucleotide in the potential homopolymer region.

4. **N Base Handling**: The algorithm treats 'N' bases (unknown nucleotides) as potential matches to any base, incrementing all counters.

## Parameters

### User-Configurable Parameters

PolyX trimming is controlled by the `PolyXTrimmerOptions` class with these parameters:

| Parameter | Default | Description |
|-----------|---------|-------------|
| `enabled` | `false` | Enables/disables PolyX trimming |
| `minLen` | `10` | Minimum length of homopolymer run to trigger trimming |

### Hardcoded Parameters

The algorithm contains several hardcoded parameters that control its behavior:

| Parameter | Value | Description |
|-----------|-------|-------------|
| `allowOneMismatchForEach` | `8` | Number of bases for which one mismatch is allowed |
| `maxMismatch` | `5` | Maximum number of mismatches allowed regardless of length |

## Implementation Details

### Data Structures

- `Read`: Contains the sequence data (`mSeq`) and quality string (`mQuality`)
- `PolyXTrimmerOptions`: Contains user-configurable trimming parameters
- `FilterResult`: Used to track statistics about the trimming operation

### Algorithm Steps in Detail

1. **Initialization**:
   - Set up counters for each base type: A, T, C, G (stored in `atcgNumbers` array)
   - Get read length (`rlen`) and sequence data pointer

2. **Scan Read from 3' End**:
   - Loop through positions starting from the 3' end (right to left)
   - For each position, identify the base and increment the corresponding counter
   - For 'N' bases, increment all base counters (A, T, C, G)

3. **Calculate Mismatch Allowance**:
   - For each position, calculate the allowed mismatches:
     `allowedMismatch = min(maxMismatch, (position+1)/allowOneMismatchForEach)`
   - This scales the allowed mismatches with the length of the potential homopolymer

4. **Check Homopolymer Criteria**:
   - For each base type, check if `(position+1) - atcgNumbers[base] <= allowedMismatch`
   - If all base types fail this check (needToBreak = true) and sufficient bases have been checked, 
     stop scanning

5. **Process Homopolymer**:
   - If a sufficient homopolymer is detected (`position+1 >= compareReq`):
     - Determine which base has the highest count in the homopolymer region
     - Adjust the trim position to the last occurrence of this base
     - Resize the read to remove the homopolymer
     - Update statistics if a FilterResult object is provided

### Integration with Main Processing Pipeline

The PolyX trimming is applied as an optional step in the read processing pipeline in `SingleEndProcessor::processSingleEnd()`:

```cpp
if(r1 != NULL) {
    if(mOptions->polyXTrim.enabled)
        PolyX::trimPolyX(r1, config->getFilterResult(), mOptions->polyXTrim.minLen);
}
```

This step occurs after initial adapter trimming but before quality filtering.

## Examples

### Example 1: Simple PolyX Tail

For a read with sequence "ACGTAAAAAAAAA" (a 5-base sequence followed by 8 As):
- With default parameters (minLen=10, enabled=true):
  - The homopolymer is not long enough to be trimmed (8 < 10)
  - Result: "ACGTAAAAAAAAA" (unchanged)

### Example 2: Long PolyX Tail

For a read with sequence "ACGTAAAAAAAAAAAAA" (a 5-base sequence followed by 12 As):
- With default parameters (minLen=10, enabled=true):
  - The homopolymer is sufficient length (12 > 10)
  - Result: "ACGT" (homopolymer trimmed)

### Example 3: PolyX with Mismatches

For a read with sequence "ACGTAAAAACAAAAAAAA" (a 5-base sequence followed by A's with a C mismatch):
- With default parameters (minLen=10, enabled=true):
  - The algorithm allows the mismatch since it's within tolerance
  - Result: "ACGT" (homopolymer with mismatch trimmed)

## Practical Considerations

1. **Performance Impact**: PolyX trimming adds minimal computational overhead as it performs a single pass through the read from the 3' end and stops when conditions are met.

2. **Effect on Read Length**: Since the trimming only affects the 3' end of reads, it can reduce read length but won't affect the alignment quality of the remaining sequence.

3. **Mismatch Tolerance Tuning**: The hardcoded parameters for mismatch tolerance are balanced to handle typical sequencing error rates. For unusually high error rate data, these might need adjustment in the source code.

4. **Statistics Tracking**: The algorithm tracks:
   - The number of reads with polyX tails trimmed
   - The number of bases trimmed
   - The base type of the polyX tail

5. **Default Settings**: The default minimum length of 10 bases works well for most applications, but may need adjustment based on the specific sequencing protocol and expected biological sequences.

## Implementation Example in Pseudocode

```
function trimPolyX(read, filterResult, minLength):
    allowOneMismatchForEach = 8
    maxMismatch = 5
    data = read.sequence
    readLength = read.length()
    
    // Initialize counters for A, T, C, G
    baseCount = [0, 0, 0, 0]
    
    position = 0
    // Scan from 3' end
    for position from 0 to readLength-1:
        base = data[readLength - position - 1]
        
        // Increment the counter for this base
        if base == 'A': baseCount[0]++
        else if base == 'T': baseCount[1]++
        else if base == 'C': baseCount[2]++
        else if base == 'G': baseCount[3]++
        else if base == 'N':
            // N could be any base, increment all
            baseCount[0]++
            baseCount[1]++
            baseCount[2]++
            baseCount[3]++
        
        // Calculate allowed mismatches
        current = position + 1
        allowedMismatch = min(maxMismatch, current / allowOneMismatchForEach)
        
        // Check if any base meets homopolymer criteria
        needToBreak = true
        for b from 0 to 3:
            if (current - baseCount[b] <= allowedMismatch):
                needToBreak = false
        
        // Stop scanning if no base meets criteria
        if needToBreak and (position >= allowOneMismatchForEach or position+1 >= minLength-1):
            break
    
    // If homopolymer detected
    if position+1 >= minLength:
        // Find the base with highest count
        poly = 0
        maxCount = baseCount[0]
        for b from 1 to 3:
            if baseCount[b] > maxCount:
                maxCount = baseCount[b]
                poly = b
        
        // Convert index to actual base
        polyBase = ['A', 'T', 'C', 'G'][poly]
        
        // Find last occurrence of polyBase
        while data[readLength - position - 1] != polyBase and position >= 0:
            position--
        
        // Trim the read
        read.resize(readLength - position - 1)
        
        // Update statistics
        if filterResult != null:
            filterResult.addPolyXTrimmed(poly, position + 1)
```

## Conclusion

The PolyX trimming algorithm in FastPlong provides an effective and efficient mechanism to remove homopolymer tails from sequencing reads. The algorithm's mismatch tolerance makes it robust against sequencing errors, while its configurable minimum length parameter allows for application-specific customization.