# Quality Filtering in FastPlong

This document describes the quality filtering algorithm in FastPlong, its implementation, and parameters. The goal is to provide sufficient detail to allow reimplementation in other languages.

## Overview

Quality filtering in FastPlong evaluates sequencing reads based on their quality scores to ensure only high-quality data is retained for downstream analysis. The filtering process examines both per-base quality scores and overall read quality, rejecting reads that fail to meet configurable thresholds.

## Algorithm Description

FastPlong implements quality filtering in three main components:

1. **Base Quality Filtering**: Examines individual base quality scores to identify low-quality bases
2. **Read-level Quality Filtering**: Makes pass/fail decisions based on aggregated quality metrics
3. **Quality-based Trimming**: Optionally trims low-quality regions from read ends

### Core Quality Filtering Algorithm

The core algorithm is implemented in the `passFilter()` method in `filter.cpp`:

```
1. Initialize counters:
   - lowQualNum: Count of bases below quality threshold
   - nBaseNum: Count of 'N' bases
   - totalQual: Sum of all quality scores

2. For each base in the read:
   - Convert Phred33 quality score: qual = qualstr[i] - 33
   - Add to totalQual
   - If qual < qualifiedQual: increment lowQualNum
   - If base is 'N': increment nBaseNum

3. Filter criteria (all must pass):
   - Percentage of low quality bases must be <= unqualifiedPercentLimit
   - Average quality must be >= avgQualReq (if enabled)
   - Number of N bases must be <= nBaseLimit
```

### Quality-based Trimming

FastPlong also implements quality-based trimming using a sliding window approach:

```
For 5' end trimming:
1. Calculate average quality in a sliding window of size windowSizeFront
2. Find the first position where window average >= qualityFront + 33
3. Trim all bases before this position
4. Additionally trim any 'N' bases immediately after this position

For 3' end trimming:
1. Calculate average quality in a sliding window of size windowSizeTail
2. Find the last position where window average >= qualityTail + 33
3. Trim all bases after this position
4. Additionally trim any 'N' bases immediately before this position
```

## Parameters

### Quality Filtering Parameters

The quality filtering is controlled by the `QualityFilteringOptions` class with these parameters:

| Parameter | Default | Description |
|-----------|---------|-------------|
| `enabled` | `true` | Enables/disables quality filtering |
| `qualifiedQual` | `'0'` (Q15) | Quality score threshold for "good" bases |
| `unqualifiedPercentLimit` | `40` | Maximum percentage of low-quality bases allowed |
| `nBaseLimit` | `5` | Maximum number of 'N' bases allowed |
| `avgQualReq` | `0` (disabled) | Minimum average quality requirement (optional) |

### Quality-based Trimming Parameters

Quality-based trimming is controlled by the `QualityCutOptions` class:

| Parameter | Default | Description |
|-----------|---------|-------------|
| `enabledFront` | `false` | Enable 5' end quality trimming |
| `enabledTail` | `false` | Enable 3' end quality trimming |
| `windowSizeFront` | `4` | Window size for 5' trimming |
| `qualityFront` | `20` | Quality threshold for 5' trimming |
| `windowSizeTail` | `4` | Window size for 3' trimming |
| `qualityTail` | `20` | Quality threshold for 3' trimming |

## Quality Score Encoding

FastPlong assumes Phred+33 encoding for quality scores, where:
- ASCII character code - 33 = Phred quality score
- Example: '!' (ASCII 33) → Q0, '5' (ASCII 53) → Q20

## Implementation Details

### Data Structures

- `Read`: Contains the sequence data (`mSeq`) and quality string (`mQuality`)
- `QualityFilteringOptions`: Contains filtering parameters
- `QualityCutOptions`: Contains trimming parameters

### Return Values

The `passFilter()` method returns these status codes:

- `PASS_FILTER`: Read passes all quality filters
- `FAIL_QUALITY`: Read fails quality thresholds
- `FAIL_N_BASE`: Read contains too many N bases
- `FAIL_LENGTH`: Read is too short
- `FAIL_TOO_LONG`: Read is too long
- `FAIL_COMPLEXITY`: Read fails complexity filter

### Optimization Considerations

1. The algorithm processes each base only once, calculating all metrics in a single pass
2. Early termination occurs when any filter threshold is exceeded
3. Quality-based trimming uses a rolling window technique for efficiency

## Algorithm Steps for Implementation

1. **Initialize**:
   - Set up quality filtering parameters
   - Create counters for low-quality bases, N bases, and total quality

2. **Process Read**:
   - For each base in the read:
     - Calculate Phred score = ASCII value - 33
     - Add to total quality sum
     - Check if base quality is below threshold
     - Check if base is 'N'

3. **Apply Filters**:
   - Calculate percentage of low-quality bases
   - Calculate average quality score
   - Apply thresholds for:
     - Percentage of low-quality bases
     - Average quality (if enabled)
     - N base count

4. **Quality Trimming** (if enabled):
   - Apply sliding window from 5' end
   - Apply sliding window from 3' end
   - Remove trimmed regions
   - Handle special cases (all N bases, etc.)

## Example

For a read with sequence "ACGTACGT" and quality string "!5?IAVH" (Phred+33):
- Quality scores: 0, 20, 30, 40, 32, 22, 39
- Average quality: 26.1
- Bases below Q15: 1 (12.5%)
- N bases: 0

With default parameters (`qualifiedQual='0'` (Q15), `unqualifiedPercentLimit=40`, `nBaseLimit=5`):
- This read would pass quality filtering

## Conclusion

The quality filtering system in FastPlong provides a comprehensive approach to ensuring sequence data quality through base-level filtering and trimming. The parameterized design allows for flexible configuration to meet the needs of different sequencing applications and quality requirements.