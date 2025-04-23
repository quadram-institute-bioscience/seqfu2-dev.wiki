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

This document provides detailed instructions for implementing the adapter trimming functionality from fastplong in Nim. It assumes you have a pre-existing FASTQ parsing library and suitable data structures for sequence reads.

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

## Implementation Notes

1. SIMD Optimization: The original code uses the Highway SIMD library for fast adapter searching. If you need this level of performance, consider using Nim's SIMD capabilities or a C binding to Highway.

2. Edit Distance: The implementation above uses a basic dynamic programming approach. For better performance, consider implementing the bit-parallel Levenshtein algorithm as in the original code.

3. Constants: Maintain the key constants (WINDOW = 200, PATTERN_LEN = 16, etc.) as they're crucial for the algorithm's behavior.

4. Memory Management: Nim has garbage collection, so explicit memory management should be less of a concern than in the C++ implementation.

5. Error Handling: Add proper error handling for edge cases like invalid inputs.

This implementation should provide all the core functionality of the adapter trimming component while being idiomatic to Nim.