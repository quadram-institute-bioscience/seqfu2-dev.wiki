# Length Filtering in FastPlong

This document describes the length filtering algorithm in FastPlong, its implementation, and parameters. The goal is to provide sufficient detail to allow reimplementation in other languages.

## Overview

Length filtering in FastPlong evaluates sequencing reads based on their length and rejects reads that are too short or too long based on configurable thresholds. This helps ensure that only reads with appropriate lengths for downstream analysis are retained.

## Algorithm Description

FastPlong implements length filtering as part of its comprehensive filtering pipeline. The length filtering component is relatively straightforward but integrates with other filtering steps.

### Core Length Filtering Algorithm

The core algorithm is implemented in the `passFilter()` method in `filter.cpp`:

```
1. Calculate read length (rlen)

2. If length filtering is enabled:
   a. If read length < requiredLength:
      - Return FAIL_LENGTH (read fails filter)
   b. If maxLength > 0 AND read length > maxLength:
      - Return FAIL_TOO_LONG (read fails filter)
```

The algorithm is simple but effective, applying both a minimum and optional maximum length constraint to each read.

## Parameters

Length filtering is controlled by the `ReadLengthFilteringOptions` class with these parameters:

| Parameter | Default | Description |
|-----------|---------|-------------|
| `enabled` | `false` | Enables/disables length filtering |
| `requiredLength` | `15` | Minimum read length (reads shorter than this are discarded) |
| `maxLength` | `0` | Maximum read length (0 means no maximum limit) |

## Implementation Details

### Data Structures

- `Read`: Contains the sequence data, with a `length()` method that returns the sequence length
- `ReadLengthFilteringOptions`: Contains filtering parameters
- The length filtering is integrated within the `Filter` class alongside other filtering methods

### Return Values

The `passFilter()` method returns these status codes for length-related filters:

- `PASS_FILTER`: Read passes all filters including length filter
- `FAIL_LENGTH`: Read is shorter than the required minimum length
- `FAIL_TOO_LONG`: Read exceeds the specified maximum length

### Code Organization

Length filtering occurs within the `passFilter()` method of the `Filter` class, which implements multiple filtering strategies:

1. First, the method checks if the read is NULL or empty and immediately fails such reads
2. Quality filtering is applied (if enabled)
3. Length filtering is applied (if enabled)
4. Complexity filtering is applied (if enabled)
5. If all filters pass, PASS_FILTER is returned

### Optimization Considerations

1. Length filtering is simple but effective
2. The check is performed only when enabled (controlled by the `enabled` flag)
3. Maximum length check is only performed when `maxLength` > 0
4. Early termination of filtering occurs when any filter fails

## Algorithm Steps for Implementation

1. **Initialize**:
   - Set up length filtering parameters (enabled, requiredLength, maxLength)

2. **Process Read**:
   - Calculate the length of the read

3. **Apply Length Filters**:
   - If length filtering is enabled:
     - Check if read length < requiredLength
       - If yes, reject read with FAIL_LENGTH
     - Check if maxLength > 0 and read length > maxLength
       - If yes, reject read with FAIL_TOO_LONG

4. **Integration**:
   - Length filtering should be integrated with other filtering steps
   - Report filtering statistics appropriately

## Example

For a read with sequence "ACGTACGTACGT" (length 12):
- With default parameters (requiredLength=15, enabled=false):
  - The filter is not applied, read passes
- With parameters (requiredLength=15, enabled=true):
  - Read length (12) < requiredLength (15), so read fails with FAIL_LENGTH
- With parameters (requiredLength=10, maxLength=20, enabled=true):
  - Read length (12) > requiredLength (10) and < maxLength (20), so read passes

## Practical Considerations

1. **Filter Order**: The order of filters may impact processing efficiency. FastPlong applies length filtering after quality filtering but before complexity filtering.

2. **Statistics and Reporting**: FastPlong tracks statistics on reads failed due to length constraints:
   - `mFilterReadStats[FAIL_LENGTH]`: Counter for reads that are too short
   - `mFilterReadStats[FAIL_TOO_LONG]`: Counter for reads that are too long

3. **Default Settings**: The default minimum length of 15 bases is a common threshold for short read sequencing, but this may need adjustment based on the specific sequencing technology and application.

4. **Maximum Length**: The optional maximum length filter (when maxLength > 0) is useful for excluding outlier reads that may be concatenated or incorrectly processed.

## Conclusion

Length filtering in FastPlong provides a simple but effective mechanism to ensure that reads meet the required length constraints for downstream analysis. The algorithm is straightforward to implement but integrates with a more comprehensive filtering pipeline for quality control of sequencing data.