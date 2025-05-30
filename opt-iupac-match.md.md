

```nim
import times, strutils, tables, random, sequtils

# Original implementation
proc matchIUPAC_original*(a, b: char): bool =
  # a=primer; b=read
  let
    metachars = @['Y','R','S','W','K','M','B','D','H','V']

  if b == 'N':
    return false
  elif a == b or a == 'N':
    return true
  elif a in metachars:
    if a == 'Y' and (b == 'C' or b == 'T'):
      return true
    if a == 'R' and (b == 'A' or b == 'G'):
      return true
    if a == 'S' and (b == 'G' or b == 'C'):
      return true
    if a == 'W' and (b == 'A' or b == 'T'):
      return true
    if a == 'K' and (b == 'T' or b == 'G'):
      return true
    if a == 'M' and (b == 'A' or b == 'C'):
      return true
    if a == 'B' and (b != 'A'):
      return true
    if a == 'D' and (b != 'C'):
      return true
    if a == 'H' and (b != 'G'):
      return true
    if a == 'V' and (b != 'T'):
      return true
  return false

# Lookup table implementation
const iupacTable = {
  'Y': {'C', 'T'},     # pYrimidines
  'R': {'A', 'G'},     # puRines  
  'S': {'G', 'C'},     # Strong (3 H-bonds)
  'W': {'A', 'T'},     # Weak (2 H-bonds)
  'K': {'T', 'G'},     # Keto
  'M': {'A', 'C'},     # aMino
  'B': {'C', 'G', 'T'}, # not A (B comes after A)
  'D': {'A', 'G', 'T'}, # not C (D comes after C)
  'H': {'A', 'C', 'T'}, # not G (H comes after G)
  'V': {'A', 'C', 'G'}  # not T (V comes after T, U)
}.toTable()

proc matchIUPAC_lookup*(a, b: char): bool =
  # a=primer; b=read
  # Quick rejections
  if b == 'N': return false
  if a == b or a == 'N': return true
  
  # Check IUPAC match using lookup
  return iupacTable.hasKey(a) and b in iupacTable[a]

# Case statement implementation  
proc matchIUPAC_case*(a, b: char): bool =
  # a=primer; b=read
  if b == 'N': return false
  if a == b or a == 'N': return true
  
  # Direct case matching for IUPAC codes
  case a:
    of 'Y': b in {'C', 'T'}
    of 'R': b in {'A', 'G'}
    of 'S': b in {'G', 'C'}
    of 'W': b in {'A', 'T'}
    of 'K': b in {'T', 'G'}
    of 'M': b in {'A', 'C'}
    of 'B': b != 'A'  # Everything except A
    of 'D': b != 'C'  # Everything except C
    of 'H': b != 'G'  # Everything except G
    of 'V': b != 'T'  # Everything except T
    else: false

# Test data generation
proc generateTestData(length: int): seq[(char, char)] =
  # Mix of standard bases and IUPAC codes
  let bases = @['A', 'T', 'G', 'C', 'N']
  let iupac = @['Y', 'R', 'S', 'W', 'K', 'M', 'B', 'D', 'H', 'V']
  let allChars = bases & iupac
  
  result = newSeq[(char, char)](length)
  randomize()
  
  for i in 0..<length:
    # 70% chance of IUPAC in first position, 90% chance of standard base in second
    let a = if rand(1.0) < 0.7: sample(iupac) else: sample(bases)
    let b = if rand(1.0) < 0.9: sample(bases) else: sample(allChars)
    result[i] = (a, b)

# Benchmark function
proc benchmark(name: string, testData: seq[(char, char)], iterations: int, 
               matchFunc: proc(a, b: char): bool) =
  echo "Benchmarking: ", name
  
  let startTime = cpuTime()
  var matchCount = 0
  
  # Run multiple iterations
  for iter in 1..iterations:
    for (a, b) in testData:
      if matchFunc(a, b):
        inc matchCount
  
  let endTime = cpuTime()
  let duration = endTime - startTime
  let totalTests = testData.len * iterations
  
  echo "  Time: ", duration.formatFloat(ffDecimal, 6), " seconds"
  echo "  Tests: ", totalTests, " (", matchCount, " matches)"
  echo "  Rate: ", (totalTests.float / duration).formatFloat(ffDecimal, 0), " tests/second"
  echo ""

# Verification function to ensure all implementations match
proc verifyImplementations(testData: seq[(char, char)]) =
  echo "Verifying implementations produce identical results..."
  var mismatches = 0
  
  for (a, b) in testData:
    let orig = matchIUPAC_original(a, b)
    let lookup = matchIUPAC_lookup(a, b)
    let case_result = matchIUPAC_case(a, b)
    
    if not (orig == lookup and lookup == case_result):
      echo "MISMATCH: (", a, ",", b, ") -> orig:", orig, " lookup:", lookup, " case:", case_result
      inc mismatches
  
  if mismatches == 0:
    echo "✓ All implementations produce identical results"
  else:
    echo "✗ Found ", mismatches, " mismatches!"
  echo ""

# Main benchmark execution
when isMainModule:
  echo "IUPAC DNA Base Matching Benchmark"
  echo "=================================="
  echo ""
  
  # Generate test data
  let testSize = 10000
  let iterations = 1000
  let testData = generateTestData(testSize)
  
  echo "Test configuration:"
  echo "  Test pairs: ", testSize
  echo "  Iterations: ", iterations  
  echo "  Total tests per method: ", testSize * iterations
  echo ""
  
  # Verify all implementations work the same
  verifyImplementations(testData[0..99])  # Test first 100 pairs
  
  # Run benchmarks
  benchmark("Original (with array allocation)", testData, iterations, matchIUPAC_original)
  benchmark("Lookup Table", testData, iterations, matchIUPAC_lookup)
  benchmark("Case Statement", testData, iterations, matchIUPAC_case)
  
  echo "Benchmark complete!"
  echo ""
  echo "Sample test cases:"
  for i in 0..9:
    let (a, b) = testData[i]
    let result = matchIUPAC_lookup(a, b)
    echo "  matchIUPAC('", a, "', '", b, "') = ", result
```