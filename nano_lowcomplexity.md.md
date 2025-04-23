  1. Clear explanation of what low complexity means in this context
  2. Required data structures and constants
  3. The core algorithm implementation
  4. Integration with the filter pipeline
  5. Command line option handling
  6. Examples showing how complexity is calculated for different sequences
  7. Performance considerations
  8. Reporting suggestions


***

# Low Complexity Filter Implementation for Nim

This document provides a detailed guide for implementing the low complexity filter functionality from fastplong in Nim. This functionality identifies and filters out sequences with low nucleotide complexity.

## Overview

The low complexity filter identifies sequences that have limited nucleotide diversity, such as homopolymers (e.g., AAAAAAAA) or simple repeats (e.g., ATATATAT). In fastplong, complexity is defined as the percentage of bases that are different from their adjacent bases.

## Data Structures

First, implement these key data structures:

```nim
type
  # Options for the low complexity filter
  LowComplexityFilterOptions = ref object
    enabled: bool
    threshold: float  # Default should be 0.3 (30%)
  
  # Main options object to hold all settings
  Options = ref object
    # ... other options ...
    complexityFilter: LowComplexityFilterOptions
  
  # Return codes for filter
  const
    PASS_FILTER = 0
    FAIL_COMPLEXITY = 24  # This should match the constant in the original code
```

## Core Algorithm

The low complexity filter algorithm is straightforward:

1. Count the number of times adjacent bases are different
2. Calculate the ratio of different-adjacent-bases to total-possible-adjacent-bases
3. Compare this ratio to the threshold

Here's the implementation:

```nim
proc passLowComplexityFilter*(r: Read, threshold: float): bool =
  ## Determines if a read passes the low complexity filter
  ## Returns true if the read passes, false if it fails
  
  # Get length of the sequence
  let length = r.seq.len
  
  # Skip very short sequences
  if length <= 1:
    return false
  
  # Count differences between adjacent bases
  var diff = 0
  for i in 0..<(length-1):
    if r.seq[i] != r.seq[i+1]:
      diff += 1
  
  # Calculate complexity as the ratio of differences to possible differences
  let complexity = float(diff) / float(length-1)
  
  # Compare to threshold
  return complexity >= threshold
```

## Integration in Filter Pipeline

The low complexity filter should be integrated with the overall filtering pipeline:

```nim
proc passFilter*(r: Read, options: Options): int =
  ## Apply all filters to a read
  ## Returns PASS_FILTER (0) if the read passes all filters,
  ## otherwise returns the specific failure code
  
  if r == nil or r.seq.len == 0:
    return FAIL_LENGTH
  
  # Apply other filters first
  # ...
  
  # Apply complexity filter if enabled
  if options.complexityFilter.enabled:
    if not passLowComplexityFilter(r, options.complexityFilter.threshold):
      return FAIL_COMPLEXITY
  
  return PASS_FILTER
```

## Command Line Options

The low complexity filter should be configurable through command line options:

```nim
# Example of command-line parsing using Nim's parseopt module
proc parseCmdLine*(): Options =
  var options = Options(
    complexityFilter: LowComplexityFilterOptions(
      enabled: false,
      threshold: 0.3
    )
  )
  
  var p = initOptParser()
  while true:
    p.next()
    case p.kind
    of cmdEnd: break
    of cmdShortOption, cmdLongOption:
      case p.key
      of "y", "low_complexity_filter":
        options.complexityFilter.enabled = true
      of "Y", "complexity_threshold":
        options.complexityFilter.threshold = parseFloat(p.val) / 100.0
      # ... other options ...
    of cmdArgument:
      # ... handle arguments ...
  
  return options
```

## Example Usage

```nim
# Create options with low complexity filter enabled
let options = Options(
  complexityFilter: LowComplexityFilterOptions(
    enabled: true,
    threshold: 0.3  # 30% complexity required
  )
)

# Process a read
let read = Read(
  name: "@read1",
  seq: "AAAAAAAAACGTACTGAAAAAAAAA",
  strand: "+",
  quality: "IIIIIIIIIIIIIIIIIIIIIII"
)

let filterResult = passFilter(read, options)
if filterResult == PASS_FILTER:
  echo "Read passed all filters"
else:
  echo "Read failed filter: ", filterResult
```

## Complexity Score Calculation

To illustrate how complexity is calculated:

1. For a sequence like "AAAAAAAAAA" (10 As):
   - diff = 0 (no adjacent bases are different)
   - length-1 = 9 (number of adjacent pairs)
   - complexity = 0/9 = 0.0 (0%)
   - This would fail with any threshold > 0

2. For a sequence like "ATATATATAT" (alternating A and T):
   - diff = 9 (every adjacent pair is different)
   - length-1 = 9
   - complexity = 9/9 = 1.0 (100%)
   - This would pass with any threshold <= 1.0

3. For a sequence like "AAAAACGGGGTT":
   - diff = 3 (A→C, G→T, T→T)
   - length-1 = 11
   - complexity = 3/11 ≈ 0.27 (27%)
   - This would fail with the default threshold of 0.3 (30%)

## Performance Considerations

1. The low complexity filter is computationally inexpensive (O(n) where n is the sequence length).

2. This filter can be applied early in the filtering pipeline to quickly eliminate obviously low-complexity reads before more expensive operations.

3. For very large datasets, consider batch processing reads to improve cache locality.

## Reporting

When a read fails the low complexity filter, you may want to:

1. Tag the read with "failed_low_complexity" if saving it
2. Increment a counter for reporting statistics
3. Log diagnostic information for debugging

```nim
# Example of tracking filter results
type
  FilterStats = ref object
    totalReads: int
    lowComplexityFailures: int
    # ... other stats ...

# Update statistics
proc updateStats(stats: FilterStats, filterResult: int) =
  stats.totalReads += 1
  if filterResult == FAIL_COMPLEXITY:
    stats.lowComplexityFailures += 1
```

## Implementation Notes

1. The default threshold is 0.3 (30%), which means at least 30% of adjacent bases must be different for a sequence to pass.

2. The low complexity filter is disabled by default in fastplong.

3. Unlike some other sequence complexity measures (like entropy), this algorithm is simple and fast, focusing specifically on changes between adjacent bases.

This implementation should provide the complete functionality of the low complexity filter component while being idiomatic to Nim.