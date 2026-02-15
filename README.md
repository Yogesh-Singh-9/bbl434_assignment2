# Sequence Alignment Using Gotoh's Algorithm

## Project Overview

This project implements **pairwise sequence alignment** using **Gotoh's algorithm** with affine gap penalties. The algorithm supports both **local (Smith-Waterman)** and **global (Needleman-Wunsch)** alignment modes for DNA/protein sequence comparison.

## What is Sequence Alignment?

Sequence alignment is a fundamental computational biology technique used to identify similarities between biological sequences (DNA, RNA, or proteins). This implementation uses dynamic programming to find the optimal alignment under specified scoring parameters.

### Algorithm: Gotoh's Algorithm
Gotoh's algorithm extends the basic alignment algorithms by incorporating **affine gap penalties**, which assign different costs for:
- **Gap opening**: Initial penalty for introducing a gap
- **Gap extension**: Penalty for each additional gap position

This provides more biologically realistic gap modeling compared to linear gap penalties.

## Features

✓ **Dual Alignment Modes**
- Global alignment (end-to-end sequence comparison)
- Local alignment (best matching subsequences)

✓ **Affine Gap Penalties**
- Separate costs for opening and extending gaps
- More realistic gap modeling

✓ **Dynamic Programming**
- Three score matrices (M, Ix, Iy) for comprehensive alignment calculation
- Full traceback support for alignment reconstruction

✓ **FASTA File Support**
- Reads standard FASTA format input files
- Handles multi-line sequences

✓ **Flexible Scoring**
- Customizable match/mismatch scores
- Adjustable gap penalties

## Project Structure

```
BBL 434 Assignment2/
├── main.py                          # Main alignment algorithm
├── seq1.fasta                       # Sample sequence 1
├── seq2.fasta                       # Sample sequence 2
├── seq1_test.fasta                  # Test sequence 1
├── seq2_test.fasta                  # Test sequence 2
├── seq1_custom.fasta                # Custom test sequence 1
├── seq2_custom.fasta                # Custom test sequence 2
├── test1_seq1.fasta                 # Test case 1 - seq 1
├── test1_seq2.fasta                 # Test case 1 - seq 2
├── test2_seq1.fasta                 # Test case 2 - seq 1
├── test2_seq2.fasta                 # Test case 2 - seq 2
├── test3_seq1.fasta                 # Test case 3 - seq 1
├── test3_seq2.fasta                 # Test case 3 - seq 2
├── generate_results.py              # Test result generator
├── ALIGNMENT_TEST_RESULTS.txt       # Comprehensive test results
└── README.md                        # This file
```

## Installation

### Requirements
- Python 3.x
- No external dependencies required (uses only standard library)

### Setup
1. Clone or download the project files
2. Ensure FASTA files are in the same directory as `main.py`
3. Run the program (see Usage section)

## Usage

### Basic Usage

```bash
python main.py
```

The program will prompt you for:

```
Enter FASTA file 1: seq1.fasta
Enter FASTA file 2: seq2.fasta
Match score: 5
Mismatch score: -4
Gap opening penalty: -8
Gap extension penalty: -2
```

### Output

```
--- LOCAL ALIGNMENT ---
Score: 27.0
Seq1: GATCGATCG
Seq2: GAT-GATCG

--- GLOBAL ALIGNMENT ---
Score: 27.0
Seq1: ATCGATCG
Seq2: AT-GATCG
```

## Input Format

### FASTA Files
Standard FASTA format with sequence header and sequence:

```
>sequence_name
ATCGATCGATCG
```

Multi-line sequences are supported:
```
>long_sequence
ATCGATCGATCG
GATCGATCGATC
ATCGATCGATCG
```

### Scoring Parameters

| Parameter | Description | Typical Range |
|-----------|-------------|----------------|
| **Match score** | Points for matching characters | 1-10 |
| **Mismatch score** | Penalty for non-matching characters | -1 to -10 |
| **Gap opening** | Penalty for introducing a gap | -3 to -15 |
| **Gap extension** | Penalty per additional gap position | -1 to -5 |

### Example Scoring Schemes

**DNA (High Stringency)**
- Match: 5, Mismatch: -4, Gap open: -8, Gap extend: -2

**DNA (Low Stringency)**
- Match: 2, Mismatch: -1, Gap open: -3, Gap extend: -1

**Protein**
- Match: 2, Mismatch: -3, Gap open: -5, Gap extend: -2

## Algorithm Details

### Dynamic Programming Matrices

The algorithm maintains three score matrices:

1. **M[i][j]**: Score of alignment ending with match/mismatch at position (i,j)
2. **Ix[i][j]**: Score of alignment ending with gap in sequence 2
3. **Iy[i][j]**: Score of alignment ending with gap in sequence 1

### Recurrence Relations

**Global Alignment:**
```
M[i][j] = max(
    M[i-1][j-1] + s(i,j),
    Ix[i-1][j-1] + s(i,j),
    Iy[i-1][j-1] + s(i,j)
)

Ix[i][j] = max(
    M[i-1][j] + gap_open,
    Ix[i-1][j] + gap_extend
)

Iy[i][j] = max(
    M[i][j-1] + gap_open,
    Iy[i][j-1] + gap_extend
)
```

**Local Alignment:**
Same recurrence with constraint: M[i][j] = max(0, recurrence)

### Time & Space Complexity
- **Time Complexity**: O(n × m) where n, m are sequence lengths
- **Space Complexity**: O(n × m) for three DP matrices

## Test Cases

### Test Case 1: Identical Sequences
**Input**: ACGTACGT vs ACGTACGT
**Params**: match=3, mismatch=-2, gap_open=-4, gap_extend=-1
**Result**: Score = 24.0 (perfect alignment)

### Test Case 2: Completely Different Sequences
**Input**: AAAA vs TTTT
**Params**: match=2, mismatch=-3, gap_open=-5, gap_extend=-2
**Result**: 
- Local: Score = 0.0 (resets at 0)
- Global: Score = -12.0 (all mismatches)

### Test Case 3: Different Length Sequences
**Input**: GCGCGC vs GCGC
**Params**: match=5, mismatch=-1, gap_open=-3, gap_extend=-1
**Result**: 
- Local: Score = 20.0 (best substring)
- Global: Score = 16.0 (with gap insertions)

### Test Case 4: Custom Sequences
**Input**: GACTTAC vs GACGC
**Params**: match=2, mismatch=-1, gap_open=-5, gap_extend=-1
**Result**: 
- Local: Score = 6.0
- Global: Score = 1.0

### Test Case 5: Simple DNA
**Input**: ATCGATCG vs ATGATCG
**Params**: match=5, mismatch=-4, gap_open=-8, gap_extend=-2
**Result**: Both modes score = 27.0

See **ALIGNMENT_TEST_RESULTS.txt** for detailed test results.

## Code Structure

### Main Functions

**`read_fasta(file_path)`**
- Reads FASTA file and returns sequence string
- Skips header lines (starting with ">")
- Concatenates multi-line sequences

**`affine_alignment(seq1, seq2, match, mismatch, gap_open, gap_extend, mode='global')`**
- Core alignment algorithm implementation
- Parameters:
  - `seq1`, `seq2`: Input sequences
  - `match`, `mismatch`: Score for character comparison
  - `gap_open`, `gap_extend`: Affine gap penalties
  - `mode`: 'global' or 'local'
- Returns: `(score, aligned_seq1, aligned_seq2)`

### Key Variables

```python
NEG_INF = float("-inf")      # Negative infinity for initialization
M, Ix, Iy                    # DP score matrices
TBM, TBIx, TBIy             # Traceback matrices
```

## Output Interpretation

### Alignment Score
- **Higher scores** = Better alignment/similarity
- **Negative scores** (global) = More gaps than matches
- **Zero score** (local) = No significant similarity found

### Aligned Sequences
- **Characters**: Match/mismatch positions
- **Dashes (-)**: Gap positions
- **Format**: One alignment per mode (local/global)

### Local vs Global

| Aspect | Local | Global |
|--------|-------|--------|
| **Scope** | Best matching region | Entire sequences |
| **Gaps** | Can ignore poor regions | Forced to align end-to-end |
| **Use Case** | Find conserved domains | Compare full sequences |
| **Score** | Often higher | Can be negative |

## Common Issues & Solutions

### Issue: "File not found"
**Solution**: Ensure FASTA files are in the same directory as main.py

### Issue: Unexpected alignment
**Solution**: Review scoring parameters - different penalties produce different alignments

### Issue: Very negative global score
**Solution**: Normal when sequences are very different - use local alignment instead

## Example Workflow

```python
# 1. Create FASTA files
# seq1.fasta: >seq1 ATCGATCG
# seq2.fasta: >seq2 ATGATCG

# 2. Run program
python main.py

# 3. Enter file names and parameters
# 4. Review local and global alignments
# 5. Interpret results based on alignment scores and gaps
```

## Biological Interpretation

- **High matching region**: Evolutionary conservation
- **Gaps**: Insertions/deletions in evolutionary history
- **Mismatches**: Point mutations
- **Gap clusters**: Major structural rearrangements

## References

- Gotoh, O. (1982). "An improved algorithm for matching biological sequences." Journal of Molecular Biology.
- Needleman, S. B., & Wunsch, C. D. (1970). "A general method applicable to the search for similarities in the amino acid sequence of two proteins."
- Smith, T. F., & Waterman, M. S. (1981). "Identification of common molecular subsequences."

## Author

**Course**: BBL 434 - Bioinformatics Programming
**Assignment**: Assignment 2 - Sequence Alignment

## License

Educational use for BBL 434 course.

---

**Last Updated**: February 15, 2026
**Version**: 1.0
