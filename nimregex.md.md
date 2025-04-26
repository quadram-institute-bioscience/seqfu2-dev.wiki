# Nim Regex Library Guide

A lightweight regular expression library for Nim with linear time complexity guarantees. While offering PCRE-like syntax, it prioritizes performance and security for untrusted input by omitting features that could lead to exponential time complexity.

## Features

### Basic Syntax
- **Characters**: `.` (any char except newline), `\d` (digit), `\D` (non-digit)
- **Unicode**: `\pN` (Unicode class), `\p{Greek}` (specific script)
- **Negation**: `\PN`, `\P{Greek}` (negated classes)
- **Escapes**: `\n`, `\x7F`, `\u007F`, `\U0010FFFF`, etc.

### Character Classes
- `[xyz]`, `[^xyz]`, `[a-z]`
- ASCII classes: `[[:alpha:]]`, `[[:^digit:]]`
- Escapes in classes: `[\[\]]` matches `[` or `]`

### Composites & Repetitions
- Concatenation (`xy`), alternation (`x|y`)
- Greedy/Lazy quantifiers: `*`, `+`, `?`, `{n,m}`, with `?` suffix for lazy matching
  - `x*?`, `x+?`, `x??`, `x{n,m}?`

### Anchors & Boundaries
- `^` (start), `$` (end), `\A` (absolute start), `\z` (absolute end)
- `\b` (word boundary), `\B` (non-boundary)

### Groups & Flags
- Capturing: `(exp)`, named `(?P<name>exp)`, non-capturing `(?:exp)`
- Inline flags: `(?i)`, `(?i:exp)` (case-insensitive), `(?m)` (multi-line)
- Flags: `i` (case-insensitive), `m` (multi-line), `s` (dot matches newline), `U` (swap greedy), `x` (whitespace ignore)

### Advanced
- Perl-style classes: `\w` (word), `\s` (whitespace), with Unicode support
- ASCII-specific classes: `[[:alnum:]]`, `[[:xdigit:]]`, etc.
- Octal/Hex escapes: `\123`, `\x{10FFFF}`

## Usage Examples

```nim
import nregex

var m: RegexMatch
if "hello world".match(re"(?P<greet>\w+) (\w+)", m):
  echo m.group("greet", "hello world") # @["hello"]
  echo m.group(2, "hello world")       # @["world"]

for match in "a1b2c3".findAll(re"\d"):
  echo match.boundaries # 1..1, 3..3, 5..5