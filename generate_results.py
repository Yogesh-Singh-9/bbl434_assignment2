import subprocess
import sys

def run_test(test_name, seq1_file, seq2_file, match, mismatch, gap_open, gap_extend):
    """Run a test case and capture output"""
    cmd = f'echo "{seq1_file}`n{seq2_file}`n{match}`n{mismatch}`n{gap_open}`n{gap_extend}" | python main.py'
    result = subprocess.run(cmd, shell=True, capture_output=True, text=True, cwd=".")
    return result.stdout

# Test cases
tests = [
    {
        "name": "Test Case 1: Identical Sequences",
        "seq1_file": "test1_seq1.fasta",
        "seq2_file": "test1_seq2.fasta",
        "seq1": "ACGTACGT",
        "seq2": "ACGTACGT",
        "match": 3,
        "mismatch": -2,
        "gap_open": -4,
        "gap_extend": -1
    },
    {
        "name": "Test Case 2: Completely Different Sequences",
        "seq1_file": "test2_seq1.fasta",
        "seq2_file": "test2_seq2.fasta",
        "seq1": "AAAA",
        "seq2": "TTTT",
        "match": 2,
        "mismatch": -3,
        "gap_open": -5,
        "gap_extend": -2
    },
    {
        "name": "Test Case 3: Different Length Sequences",
        "seq1_file": "test3_seq1.fasta",
        "seq2_file": "test3_seq2.fasta",
        "seq1": "GCGCGC",
        "seq2": "GCGC",
        "match": 5,
        "mismatch": -1,
        "gap_open": -3,
        "gap_extend": -1
    },
    {
        "name": "Test Case 4: Custom Sequences (GACTTAC vs GACGC)",
        "seq1_file": "seq1_custom.fasta",
        "seq2_file": "seq2_custom.fasta",
        "seq1": "GACTTAC",
        "seq2": "GACGC",
        "match": 2,
        "mismatch": -1,
        "gap_open": -5,
        "gap_extend": -1
    },
    {
        "name": "Test Case 5: Simple Sequences",
        "seq1_file": "seq1_test.fasta",
        "seq2_file": "seq2_test.fasta",
        "seq1": "ATCGATCG",
        "seq2": "ATGATCG",
        "match": 5,
        "mismatch": -4,
        "gap_open": -8,
        "gap_extend": -2
    }
]

# Generate output file
output_file = "ALIGNMENT_TEST_RESULTS.txt"
with open(output_file, "w") as f:
    f.write("="*80 + "\n")
    f.write("SEQUENCE ALIGNMENT ALGORITHM - TEST RESULTS\n")
    f.write("Using Gotoh's Algorithm for Affine Gap Penalties\n")
    f.write("="*80 + "\n\n")
    
    for i, test in enumerate(tests, 1):
        f.write(f"{test['name']}\n")
        f.write("-" * 80 + "\n")
        f.write(f"Input Sequence 1: {test['seq1']}\n")
        f.write(f"Input Sequence 2: {test['seq2']}\n\n")
        f.write(f"Scoring Parameters:\n")
        f.write(f"  Match Score:           {test['match']}\n")
        f.write(f"  Mismatch Score:        {test['mismatch']}\n")
        f.write(f"  Gap Opening Penalty:   {test['gap_open']}\n")
        f.write(f"  Gap Extension Penalty: {test['gap_extend']}\n\n")
        
        output = run_test(test['name'], test['seq1_file'], test['seq2_file'], 
                         test['match'], test['mismatch'], test['gap_open'], test['gap_extend'])
        f.write(output)
        f.write("\n" + "="*80 + "\n\n")

print(f"✓ Test results saved to: {output_file}")
print(f"✓ File location: {output_file}")
