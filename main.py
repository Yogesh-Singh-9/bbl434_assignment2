import sys

# Define negative infinity for initialization
NEG_INF = float("-inf")

def read_fasta(file_path):
    """Reads a FASTA file and returns the sequence string."""
    seq = ""
    try:
        with open(file_path, "r") as f:
            for line in f:
                if not line.startswith(">"):
                    seq += line.strip()
    except FileNotFoundError:
        print(f"Error: File {file_path} not found.")
        sys.exit(1)
    return seq

def affine_alignment(seq1, seq2, match, mismatch, gap_open, gap_extend, mode='global'):
    """
    Performs pairwise alignment using Gotoh's algorithm for affine gaps.
    Supports both 'global' and 'local' modes.
    """
    n, m = len(seq1), len(seq2)
    
    # Initialize DP Matrices
    # M: Match/Mismatch, Ix: Gap in Seq2, Iy: Gap in Seq1
    M = [[0.0 if mode == 'local' else NEG_INF for _ in range(m+1)] for _ in range(n+1)]
    Ix = [[0.0 if mode == 'local' else NEG_INF for _ in range(m+1)] for _ in range(n+1)]
    Iy = [[0.0 if mode == 'local' else NEG_INF for _ in range(m+1)] for _ in range(n+1)]
    
    # Traceback matrices to store the source state
    TBM = [[None]*(m+1) for _ in range(n+1)]
    TBIx = [[None]*(m+1) for _ in range(n+1)]
    TBIy = [[None]*(m+1) for _ in range(n+1)]

    # --- Initialization ---
    if mode == 'global':
        M[0][0] = 0.0
        # For global, first row/col represent leading gaps
        for i in range(1, n+1):
            Ix[i][0] = gap_open + (i-1) * gap_extend
            TBIx[i][0] = "Ix" if i > 1 else "M"
        for j in range(1, m+1):
            Iy[0][j] = gap_open + (j-1) * gap_extend
            TBIy[0][j] = "Iy" if j > 1 else "M"
    
    def get_score(a, b):
        return match if a == b else mismatch

    # --- Fill DP tables (Gotoh Formulation) ---
    max_score = -1.0
    best_pos = (0, 0, "M")

    for i in range(1, n+1):
        for j in range(1, m+1):
            s = get_score(seq1[i-1], seq2[j-1])

            # 1. Recurrence for M[i][j] (Match/Mismatch)
            candidates_M = [
                (M[i-1][j-1] + s, "M"), 
                (Ix[i-1][j-1] + s, "Ix"), 
                (Iy[i-1][j-1] + s, "Iy")
            ]
            best_val_M, best_state_M = max(candidates_M, key=lambda x: x[0])
            
            # Local constraint: M[i][j] = max(0, recurrences)
            if mode == 'local' and best_val_M < 0:
                M[i][j], TBM[i][j] = 0.0, None
            else:
                M[i][j], TBM[i][j] = best_val_M, best_state_M

            # 2. Recurrence for Ix[i][j] (Gap in Seq2)
            candidates_Ix = [
                (M[i-1][j] + gap_open, "M"), 
                (Ix[i-1][j] + gap_extend, "Ix")
            ]
            Ix[i][j], TBIx[i][j] = max(candidates_Ix, key=lambda x: x[0])
            if mode == 'local' and Ix[i][j] < 0: Ix[i][j], TBIx[i][j] = 0.0, None

            # 3. Recurrence for Iy[i][j] (Gap in Seq1)
            candidates_Iy = [
                (M[i][j-1] + gap_open, "M"), 
                (Iy[i][j-1] + gap_extend, "Iy")
            ]
            Iy[i][j], TBIy[i][j] = max(candidates_Iy, key=lambda x: x[0])
            if mode == 'local' and Iy[i][j] < 0: Iy[i][j], TBIy[i][j] = 0.0, None

            # For Local, track the overall maximum score in the matrix
            if mode == 'local':
                for val, state_label in [(M[i][j], "M"), (Ix[i][j], "Ix"), (Iy[i][j], "Iy")]:
                    if val > max_score:
                        max_score = val
                        best_pos = (i, j, state_label)

    # --- Traceback ---
    align1, align2 = [], []
    
    if mode == 'global':
        final_candidates = [(M[n][m], "M"), (Ix[n][m], "Ix"), (Iy[n][m], "Iy")]
        score, state = max(final_candidates, key=lambda x: x[0])
        i, j = n, m
    else:
        # Local traceback starts at the highest scoring cell
        score, (i, j, state) = max_score, best_pos

    while state is not None:
        if mode == 'global' and i == 0 and j == 0: break
        
        if state == "M":
            prev_state = TBM[i][j]
            align1.append(seq1[i-1])
            align2.append(seq2[j-1])
            i -= 1; j -= 1
            state = prev_state
        elif state == "Ix":
            prev_state = TBIx[i][j]
            align1.append(seq1[i-1])
            align2.append("-")
            i -= 1
            state = prev_state
        elif state == "Iy":
            prev_state = TBIy[i][j]
            align1.append("-")
            align2.append(seq2[j-1])
            j -= 1
            state = prev_state
        
        # Local alignment stops when the score hits 0 (None state)
        if mode == 'local' and state is None: break

    return score, "".join(reversed(align1)), "".join(reversed(align2))

if __name__ == "__main__":
    # Input from User
    f1_path = input("Enter FASTA file 1: ")
    f2_path = input("Enter FASTA file 2: ")
    seq1 = read_fasta(f"input/{f1_path}")
    seq2 = read_fasta(f"input/{f2_path}")
    
    match_val = float(input("Match score: "))
    mismatch_val = float(input("Mismatch score: "))
    gap_open_val = float(input("Gap opening penalty: "))
    gap_extend_val = float(input("Gap extension penalty: "))

    # Run and Print Both Alignments
    for mode in ['local', 'global']:
        score, a1, a2 = affine_alignment(seq1, seq2, match_val, mismatch_val, gap_open_val, gap_extend_val, mode)
        print(f"\n--- {mode.upper()} ALIGNMENT ---")
        print(f"Score: {score}")
        print(f"Seq1: {a1}")
        print(f"Seq2: {a2}")