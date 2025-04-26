# Lua-Style Pattern Matching Library Guide

A Nim port of Lua's pattern matching engine from Lua 5.3.4. Designed for lightweight text processing with familiar Lua syntax, but with significant differences from standard regex implementations.

## Features

### Basic Syntax
- **Characters**: `.` (any char), `%a` (letter), `%d` (digit), `%s` (whitespace)
- **Custom Classes**: `[a-z]`, `[^abc]` (negation)
- **Escapes**: `%%` (literal %), `%n` (newline), `%x` (hex digits)
- **Repetitions**:
  - `*` (0 or more, greedy)
  - `+` (1 or more, greedy)
  - `-` (0 or more, **lazy**)
  - `?` (0 or 1)

### Special Sequences
- `%bxy` - Balanced matches (e.g., `%b()` for parentheses)
- `%f[class]` - Frontier pattern (transition between classes)
- `%1`-%9 - Capture references

### Captures
- `(pattern)` - Anonymous captures
- Nested captures via multiple `()`
- Position captures with empty `()`

## Limitations vs Python's `re` Module

### Fundamental Differences
1. **Syntax Dialect**:
   - Uses `%` instead of `\` for escapes (`%d` vs `\d`)
   - No standard regex anchors (`^`/`$` work differently)
   - Frontier patterns (`%f`) instead of word boundaries

2. **Missing Features**:
   - No lookaheads/lookbehinds
   - No alternation (`|` operator)
   - No possessive quantifiers
   - No Unicode property support (`\p{Nd}` etc.)
   - No case-insensitive flag

3. **Quantifier Behavior**:
   - Only `-` for lazy matching (no `*?`/`+?`)
   - No `{n,m}` quantifier syntax

4. **Character Classes**:
   - Limited predefined classes (`%w` = `[a-zA-Z]`, no `\W` equivalent)
   - No shorthand for common groups (`\s` = `[ \t\r\n\v\f]` only)

5. **Capture Limitations**:
   - Maximum 9 captures (`%1`-`%9`)
   - No named captures
   - No non-capturing groups

### Behavioral Notes
- `^` only works at start *unless* explicitly placed
- `$` matches end of string *or* before newline at end
- Frontier patterns (`%f[class]`) require manual class definition
- Balanced matches (`%bxy`) only handle single-character delimiters

## Usage Examples

```nim
import your_lua_pattern_lib

# Basic capture
let (num, animal) = "3 foxes".match2("(%d+) (%a+)")
echo "Count: ", num, " Animal: ", animal  # Count: 3 Animal: foxes

# Balanced match
let code = "print('hello() world')"
let balanced = code.match1("%b''")  # captures "'hello() world'"

# Lazy quantifier
let (first_word) = "abc---def".match1("(.-)%---")
echo first_word  # "ABC"

---
## When to Use This Library

✅ Good For:

Simple text extraction (CSV parsing, log formats)

Lua developers needing familiar patterns

Environments requiring minimal dependencies

Cases avoiding regex complexity/backtracking

❌ Avoid For:

Unicode-heavy text processing

Complex pattern matching needing lookarounds

Regex feature parity requirements

Capture groups >9 or needing names

## Performance Notes
Linear complexity for most patterns

No backtracking explosions (like PCRE)

Generally faster than full regex engines for supported patterns

## Migration Tips
Convert \d → %d, \w → %a, \s → %s

Use - instead of *? for lazy matching

Implement alternations via multiple match calls

Use %bxy instead of lookaheads for balanced content