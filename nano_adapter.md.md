  1. Required data structures
  2. Complete implementations for all core algorithms:
    - Edit distance calculation
    - Adapter search with mismatch tolerance
    - 5' adapter trimming
    - 3' adapter trimming
    - Multi-adapter trimming
    - Middle adapter detection
  3. A selection of the most important known adapter sequences to reuse
  4. Implementation notes for optimization and Nim-specific considerations


***

# Adapter Trimming Implementation for Nim

This document provides detailed instructions for implementing the adapter trimming functionality from Seqfu in Nim. It assumes you have a pre-existing FASTQ parsing library and suitable data structures for sequence reads.

## Data Structures

First, implement these key data structures:

```nim
type
  Read = ref object
    name*: string
    seq*: string
    strand*: string
    quality*: string
    
  FilterResult = ref object
    adaptersTrimmed: seq[string]
    
  AdapterTrimmer = ref object
    # This will be a static class with methods only
```

## Core Algorithm Functions

### 1. Edit Distance Calculation

This is a key dependency for adapter detection:

```nim
proc editDistance*(a, b: string): int =
  ## Dynamic programming implementation of Levenshtein distance
  let aLen = a.len
  let bLen = b.len
  
  # Special cases
  if aLen == 0: return bLen
  if bLen == 0: return aLen
  
  # Create distance matrix
  var d = newSeqWith(aLen+1, newSeq[int](bLen+1))
  
  # Initialize first row and column
  for i in 0..aLen: d[i][0] = i
  for j in 0..bLen: d[0][j] = j
  
  # Fill the matrix
  for i in 1..aLen:
    for j in 1..bLen:
      let cost = if a[i-1] == b[j-1]: 0 else: 1
      d[i][j] = min(
        d[i-1][j] + 1,        # deletion
        d[i][j-1] + 1,        # insertion
        d[i-1][j-1] + cost    # substitution
      )
  
  return d[aLen][bLen]
```

### 2. Adapter Search Function

This is the most complex function that finds adapter sequences:

```nim
proc searchAdapter*(read: string, adapter: string, edMax = 0.25, 
                   searchStart = 0, searchLen = -1, 
                   asLeftAsPossible = false, asRightAsPossible = false): int =
  ## Searches for adapter within a read sequence with tolerance for mismatches
  ## Returns position of adapter in read or -1 if not found
  
  let rlen = read.len
  let alen = adapter.len
  
  # Calculate threshold based on allowed edit distance ratio
  let threshold = int(round(edMax * float(alen)))
  
  # Determine search boundary
  var searchEnd = rlen
  if searchLen > 0:
    searchEnd = min(rlen, searchLen + searchStart)
  
  # Check if adapter can fit in remaining sequence
  if searchStart + alen > rlen:
    return -1
  
  var minMismatch = 99999  # initialized with a large mismatch
  var pos = -1
  
  # Different search strategies based on parameters
  if asLeftAsPossible:
    # From left to right, return immediately if find a match below threshold
    for p in searchStart..<(searchEnd - alen):
      var mismatch = 0
      for i in 0..<alen:
        if read[p+i] != adapter[i]:
          mismatch += 1
      
      if mismatch <= threshold:
        return p
      
      if mismatch < minMismatch:
        minMismatch = mismatch
        pos = p
  
  elif asRightAsPossible and searchEnd > alen:
    # From right to left, return immediately if find a match below threshold
    for p in countdown(searchEnd - alen, searchStart):
      var mismatch = 0
      for i in 0..<alen:
        if read[p+i] != adapter[i]:
          mismatch += 1
      
      if mismatch <= threshold:
        return p
      
      if mismatch < minMismatch:
        minMismatch = mismatch
        pos = p
  
  else:
    # Standard search for best match
    for p in searchStart..<(searchEnd - alen):
      var mismatch = 0
      for i in 0..<alen:
        if read[p+i] != adapter[i]:
          mismatch += 1
      
      if mismatch < minMismatch:
        minMismatch = mismatch
        pos = p
  
  # Verify with full edit distance for the best candidate position
  if pos >= 0:
    let ed = editDistance(read[pos..<(pos+alen)], adapter)
    if ed <= threshold:
      return pos
  
  return -1
```

### 3. Trim by Sequence Start (5' end)

```nim
proc trimBySequenceStart*(r: Read, fr: FilterResult, adapter: string, 
                          edMax = 0.3, trimmingExtension = 10): int =
  ## Trims adapter from the 5' end of the read
  ## Returns number of bases trimmed
  
  const WINDOW = 200
  const PATTERN_LEN = 16
  
  let rlen = r.seq.len
  let alen = adapter.len
  
  if rlen < PATTERN_LEN:
    return 0
  
  let plen = min(PATTERN_LEN, alen)
  
  # Search by full match
  var mpos = searchAdapter(r.seq, adapter, edMax, 0, WINDOW, false, true)
  if mpos >= 0:
    # Extend to make a cleaner trimming
    mpos = min(mpos + trimmingExtension, rlen - alen)
    if fr != nil:
      fr.adaptersTrimmed.add(adapter)
    
    # Trim the front part of the read
    r.seq = r.seq[(mpos + alen)..^1]
    r.quality = r.quality[(mpos + alen)..^1]
    
    return mpos + alen
  
  # Adapter not found by full match, try partial match
  var mined = -1
  var pos = -1
  
  # From tail to front, search by partly match using edit distance
  for p in 0..<min(rlen-plen, WINDOW-plen):
    let readPart = r.seq[p..<(p+plen)]
    let adapterPart = adapter[(alen-plen)..^1]
    let ed = editDistance(readPart, adapterPart)
    
    if ed <= int(round(edMax * float(plen))):
      if pos < 0:
        pos = p
        mined = ed
      elif ed >= mined:  # last one is best
        discard  # keep previous one
      else:
        pos = p
        mined = ed
  
  if pos >= 0:
    # Extend to compare the whole adapter
    let cmplen = min(pos + plen, alen)
    let ed = editDistance(
      r.seq[pos + plen - cmplen..<(pos + plen)], 
      adapter[alen - cmplen..^1]
    )
    
    if ed <= int(round(edMax * float(cmplen))):
      # Extend to make a cleaner trimming
      pos = min(pos + trimmingExtension, rlen - alen)
      if fr != nil:
        fr.adaptersTrimmed.add(adapter[alen - cmplen..^1])
      
      # Trim the front part
      r.seq = r.seq[(pos + plen)..^1]
      r.quality = r.quality[(pos + plen)..^1]
      
      return pos + plen
  
  return 0
```

### 4. Trim by Sequence End (3' end)

```nim
proc trimBySequenceEnd*(r: Read, fr: FilterResult, adapter: string, 
                        edMax = 0.3, trimmingExtension = 10): int =
  ## Trims adapter from the 3' end of the read
  ## Returns number of bases trimmed
  
  const WINDOW = 200
  const PATTERN_LEN = 16
  
  let rlen = r.seq.len
  let alen = adapter.len
  
  if rlen < PATTERN_LEN:
    return 0
  
  let plen = min(PATTERN_LEN, alen)
  
  # Search by full match
  let searchStart = max(0, rlen - WINDOW)
  var mpos = searchAdapter(r.seq, adapter, edMax, searchStart, WINDOW, true, false)
  if mpos >= 0:
    # Extend to make a cleaner trimming
    mpos = max(0, mpos - trimmingExtension)
    if fr != nil:
      fr.adaptersTrimmed.add(adapter)
    
    # Trim the end part of the read
    r.seq = r.seq[0..<mpos]
    r.quality = r.quality[0..<mpos]
    
    return rlen - mpos
  
  # Adapter not found by full match, try partial match
  var mined = -1
  var pos = -1
  
  # From tail to front
  for p in 0..<min(rlen-plen, WINDOW-plen):
    let readPart = r.seq[rlen - plen - p..<(rlen - p)]
    let adapterPart = adapter[0..<plen]
    let ed = editDistance(readPart, adapterPart)
    
    if ed <= int(round(edMax * float(plen))):
      if pos < 0:
        pos = p
        mined = ed
      elif ed > mined:  # last one is best
        break
      else:
        pos = p
        mined = ed
  
  if pos > 0:
    # Extend to compare the whole adapter
    let cmplen = min(pos + plen, alen)
    let ed = editDistance(
      r.seq[rlen - plen - pos..<(rlen - pos)],
      adapter[0..<cmplen]
    )
    
    if ed <= int(round(edMax * float(cmplen))):
      # Extend to make a cleaner trimming
      pos = min(pos + trimmingExtension, rlen - plen)
      if fr != nil:
        fr.adaptersTrimmed.add(adapter[0..<cmplen])
      
      # Trim the end part
      r.seq = r.seq[0..<(rlen - plen - pos)]
      r.quality = r.quality[0..<(rlen - plen - pos)]
      
      return pos + plen
  
  return 0
```

### 5. Trim By Multiple Sequences

```nim
proc trimByMultiSequences*(r: Read, fr: FilterResult, adapterList: seq[string], 
                          edMax = 0.3, trimmingExtension = 10): int =
  ## Trims read using multiple adapter sequences
  ## Returns total number of bases trimmed
  
  var trimmed = 0
  
  for adapter in adapterList:
    trimmed += trimBySequenceStart(r, fr, adapter, edMax, trimmingExtension)
    trimmed += trimBySequenceEnd(r, fr, adapter, edMax, trimmingExtension)
  
  return trimmed
```

### 6. Find Middle Adapters

```nim
proc findMiddleAdapters*(r: Read, startAdapter, endAdapter: string, 
                         edMax = 0.3, trimmingExtension = 10): tuple[start: int, len: int] =
  ## Finds adapters in the middle of a read
  ## Returns (start, length) of the adapter region, or (-1, -1) if not found
  
  var start = -1
  var length = -1
  
  let startAdapterPos = searchAdapter(r.seq, startAdapter, edMax)
  let endAdapterPos = searchAdapter(r.seq, endAdapter, edMax)
  
  if startAdapterPos >= 0 and endAdapterPos >= 0:
    start = min(startAdapterPos, endAdapterPos)
    var finish = max(startAdapterPos + startAdapter.len, endAdapterPos + endAdapter.len)
    
    start = max(0, start - trimmingExtension)
    finish = min(r.seq.len, finish + trimmingExtension)
    length = finish - start
    return (start, length)
  
  elif startAdapterPos >= 0:
    var finish = min(r.seq.len, startAdapterPos + startAdapter.len + trimmingExtension)
    start = max(0, startAdapterPos - trimmingExtension)
    length = finish - start
    return (start, length)
  
  elif endAdapterPos >= 0:
    var finish = min(r.seq.len, endAdapterPos + endAdapter.len + trimmingExtension)
    start = max(0, endAdapterPos - trimmingExtension)
    length = finish - start
    return (start, length)
  
  return (start, length)
```

## Known Adapters

Include these common adapter sequences (a subset of the most important ones from the original codebase):

```nim
proc getKnownAdapters*(): Table[string, string] =
  ## Returns a table of known adapter sequences and their descriptions
  result = {
    # Illumina TruSeq Adapters
    "AGATCGGAAGAGCACACGTCTGAACTCCAGTCA": "Illumina TruSeq Adapter Read 1",
    "AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT": "Illumina TruSeq Adapter Read 2",
    
    # Illumina Small RNA Adapters
    "GATCGTCGGACTGTAGAACTCTGAACGTGTAGA": "Illumina Small RNA Adapter Read 2",
    
    # Illumina PCR Primers
    "AATGATACGGCGACCACCGAGATCTACACGTTCAGAGTTCTACAGTCCGA": "Illumina RNA PCR Primer",
    "CAAGCAGAAGACGGCATACGAGCTCTTCCGATCT": "Illumina Single End Adapter 2",
    
    # PolyA sequences (common in RNA-seq)
    "AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA": "polyA",
    
    # MGI/BGI adapters
    "AAGTCGGAGGCCAAGCGGTCTTAGGAAGACAA": "MGI/BGI adapter (forward)",
    "AAGTCGGATCGTAGCCATGTCGTTCTGTGAGCCAAGGAGTTG": "MGI/BGI adapter (reverse)",
    
    # Other common adapters
    "CTGTCTCTTATACACATCTCCGAGCCCACGAGAC": "Nextera Transposase 1",
    "CTGTCTCTTATACACATCTGACGCTGCCGACGA": "Nextera Transposase 2",
  }.toTable
```
---

# nano_adapt Algorithm and Implementation Details

nano_adapt is a tool designed to remove adapter sequences from Oxford Nanopore reads. It can identify and trim adapters from read ends, as well as split or discard reads containing internal adapters.

## Basic Overview

nano_adapt works by:

1. Detecting which adapter sets are present in a sample of reads
2. Trimming adapters from read ends
3. Optionally splitting reads at internal adapter sites
4. Optionally binning reads based on detected barcodes

The tool accomplishes these tasks through sequence alignment, scoring matches between known adapter sequences and parts of the reads.

## Core Algorithm

### 1. Adapter Detection

nano_adapt first examines a sample of reads to determine which adapter sets are present:

```
1. Sample a subset of reads (default: 20,000 reads)
2. For each read and each known adapter set:
   a. Check the start of the read (first 150 bp by default) against the start adapter sequence
   b. Check the end of the read (last 150 bp by default) against the end adapter sequence
   c. Score the alignments using global alignment with free end gaps (SeqAn library)
3. For each adapter set, track the best score achieved across all sample reads
4. Consider adapter sets with scores above the threshold (default: 90%) to be present
```

### 2. End Trimming

Once adapter sets are identified, nano_adapt trims adapters from read ends:

```
1. For each read:
   a. Align adapters to the start of the read (first 150 bp by default)
   b. If an alignment exceeds the end threshold (default: 75%), trim the read start
   c. Add extra trimming (default: 2 bp) next to the adapter
   d. Repeat for the end of the read
```

### 3. Middle Adapter Processing

nano_adapt can identify and handle adapters in the middle of reads:

```
1. For each read:
   a. Align all adapters to the entire read
   b. If an alignment exceeds the middle threshold (default: 90%):
      i. Record the adapter position
      ii. Mask the aligned region and continue searching for more adapters
   c. Based on user preference:
      i. Split the read at adapter positions (default)
      ii. OR discard reads with internal adapters (--discard_middle)
   d. When splitting, apply asymmetric trimming around the adapter:
      i. "Good side" trimming (default: 10 bp)
      ii. "Bad side" trimming (default: 100 bp)
```

### 4. Barcode Binning (Optional)

nano_adapt can sort reads by their barcode:

```
1. Determine if barcodes are in forward or reverse orientation
2. For each read:
   a. Score all barcode alignments at read start and end
   b. Apply barcode threshold (default: 75%) to identify confident matches
   c. Require sufficient difference (default: 5%) between best and second-best barcode
   d. Optionally require barcode matches at both read ends (--require_two_barcodes)
   e. Sort reads into bins based on their barcode assignment
```

## Alignment Algorithm

nano_adapt uses the SeqAn bioinformatics library for adapter alignment:

1. Performs global alignment with free end gaps (allowing adapters to align partially)
2. Uses a scoring scheme with the following default values:
   - Match: +3
   - Mismatch: -6
   - Gap opening: -5
   - Gap extension: -2
3. Calculates percentage identity for two metrics:
   - Aligned region: percentage of matching bases in the aligned region
   - Full adapter: percentage of matching bases considering the full adapter length

## Key Parameters and Default Values

### Main Parameters

| Parameter | Default | Description |
|-----------|---------|-------------|
| `--verbosity` | 1 | Level of progress information (0-3) |
| `--threads` | Min(CPU count, 16) | Number of threads for alignment |
| `--check_reads` | 10000 | Number of reads to check for adapter presence |
| `--scoring_scheme` | "3,-6,-5,-2" | Alignment scoring (match,mismatch,gap open,gap extend) |

### Adapter Detection Parameters

| Parameter | Default | Description |
|-----------|---------|-------------|
| `--adapter_threshold` | 90.0 | Min identity % to consider adapter present (0-100) |

### End Trim Parameters

| Parameter | Default | Description |
|-----------|---------|-------------|
| `--end_size` | 150 | Size of read ends to check for adapters (bp) |
| `--min_trim_size` | 4 | Minimum size of adapter alignment (bp) |
| `--extra_end_trim` | 2 | Additional bases to remove next to adapters (bp) |
| `--end_threshold` | 75.0 | Min identity % to trim end adapters (0-100) |

### Middle Adapter Parameters

| Parameter | Default | Description |
|-----------|---------|-------------|
| `--no_split` | false | Skip splitting reads based on middle adapters |
| `--discard_middle` | false | Discard reads with middle adapters |
| `--middle_threshold` | 90.0 | Min identity % for middle adapters (0-100) |
| `--extra_middle_trim_good_side` | 10 | Additional bases to remove on "good" side (bp) |
| `--extra_middle_trim_bad_side` | 100 | Additional bases to remove on "bad" side (bp) |
| `--min_split_read_size` | 1000 | Minimum size for split read segments (bp) |

### Barcode Binning Parameters

| Parameter | Default | Description |
|-----------|---------|-------------|
| `--barcode_threshold` | 75.0 | Min identity % for barcode assignment (0-100) |
| `--barcode_diff` | 5.0 | Min difference % between best and second-best barcode (0-100) |
| `--require_two_barcodes` | false | Require barcode match at both start and end |
| `--untrimmed` | false | Bin reads without trimming |
| `--discard_unassigned` | false | Discard unassigned reads |

## Adapter Sequences

nano_adapt includes adapter sequences for multiple Nanopore library preparation kits:

### Library Preparation Adapters

#### SQK-NSK007
- Start (Y_Top): `AATGTACTTCGTTCAGTTACGTATTGCT`
- End (Y_Bottom): `GCAATACGTAACTGAACGAAGT`

#### Rapid
- Adapter: `GTTTTCGCATTTATCGTGAAACGCTTTCGCGTTTTTCGTGCGCCGCTTCA`

#### RBK004_upstream
- Upstream: `AATGTACTTCGTTCAGTTACGGCTTGGGTGTTTAACC`

#### SQK-MAP006
- Start (Y_Top): `GGTTGTTTCTGTTGGTGCTGATATTGCT`
- End (Y_Bottom): `GCAATATCAGCACCAACAGAAA`

#### SQK-MAP006 short
- Start (Y_Top): `CGGCGTCTGCTTGGGTGTTTAACCT`
- End (Y_Bottom): `GGTTAAACACCCAAGCAGACGCCG`

#### PCR adapters
1. PCR adapters 1:
   - Start: `ACTTGCCTGTCGCTCTATCTTC`
   - End: `GAAGATAGAGCGACAGGCAAGT`
2. PCR adapters 2:
   - Start: `TTTCTGTTGGTGCTGATATTGC`
   - End: `GCAATATCAGCACCAACAGAAA`
3. PCR adapters 3:
   - Start: `TACTTGCCTGTCGCTCTATCTTC`
   - End: `GAAGATAGAGCGACAGGCAAGTA`

#### 1D² adapters
1. Part 1:
   - Start: `GAGAGGTTCCAAGTCAGAGAGGTTCCT`
   - End: `AGGAACCTCTCTGACTTGGAACCTCTC`
2. Part 2:
   - Start: `CTTCGTTCAGTTACGTATTGCTGGCGTCTGCTT`
   - End: `CACCCAAGCAGACGCCAGCAATACGTAACT`

#### cDNA SSP
- Start: `TTTCTGTTGGTGCTGATATTGCTGCCATTACGGCCGGG`
- End: `CCCGGCCGTAATGGCAGCAATATCAGCACCAACAGAAA`

### Barcode Sequences

The tool includes a comprehensive set of barcode sequences:

- Native barcodes (1-12): Reverse orientation
- PCR and rapid barcodes (1-96): Forward orientation

Full barcode adapter sequences are generated by combining the barcode sequence with appropriate upstream and downstream adapter contexts.

## Implementation Details

### C++ Alignment Internals

The adapter alignment is implemented in C++ using the SeqAn library:

1. `adapterAlignment` function performs global alignment with free end gaps
2. Creates a string containing comma-separated results:
   - Read start position
   - Read end position
   - Adapter start position
   - Adapter end position
   - Raw alignment score
   - Aligned region percent identity
   - Full adapter percent identity

### Comprehensive Barcode Handling

nano_adapt can handle various types of barcoding kits:

1. Native barcoding: Uses reverse complement barcodes at the start and forward barcodes at the end
2. PCR and rapid barcodes: Uses forward barcodes at the start and reverse complement at the end
3. Support for barcode validation against Albacore calls (will mark as unassigned if they disagree)

## Special Case Handling

- RNA reads: Automatically detects and handles reads with more Us than Ts
- 1D² adapter detection: Special handling to avoid confusion with SQK-MAP006_short adapters
- Multiple adapter occurrences: Iterative masking to find all adapter instances in a single read
- Full adapter construction: Dynamically builds complete adapter sequences based on detected components

## Reimplementation Recommendations

When reimplementing nano_adapt in another language, consider:

1. Using an existing bioinformatics library with global alignment capabilities
2. Prioritizing performance for adapter alignment (this is the most computationally intensive part)
3. Careful handling of the adapter and barcode thresholds, which significantly impact results
4. Implementing parallel processing for both adapter detection and read processing
5. Maintaining the asymmetric trimming for middle adapters (10bp/100bp defaults)
6. Preserving the original set of adapter sequences for compatibility

---

## Implementation Notes

1. SIMD Optimization: The original code uses the Highway SIMD library for fast adapter searching. If you need this level of performance, consider using Nim's SIMD capabilities or a C binding to Highway.

2. Edit Distance: The implementation above uses a basic dynamic programming approach. For better performance, consider implementing the bit-parallel Levenshtein algorithm as in the original code.

3. Constants: Maintain the key constants (WINDOW = 200, PATTERN_LEN = 16, etc.) as they're crucial for the algorithm's behavior.

4. Memory Management: Nim has garbage collection, so explicit memory management should be less of a concern than in the C++ implementation.

5. Error Handling: Add proper error handling for edge cases like invalid inputs.

This implementation should provide all the core functionality of the adapter trimming component while being idiomatic to Nim.