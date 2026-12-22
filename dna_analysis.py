def validate_dna(sequence):
    sequence = sequence.upper()
    valid_bases = set('ATGCN')
    for base in sequence:
        if base not in valid_bases:
            return False
    return True
def analyze_dna(sequence):
    sequence = sequence.upper()
    if not sequence:
        raise ValueError("DNA sequence is empty.")
    if not validate_dna(sequence):
        raise ValueError("Invalid DNA sequence.")
    length = len(sequence)
    a_count = sequence.count('A')
    t_count = sequence.count('T')
    c_count = sequence.count('C')
    g_count = sequence.count('G')
    n_count = sequence.count('N')
    gc_content = ((g_count + c_count)/length)*100
    at_content = ((a_count + t_count)/length)*100
    return {
        "length": length,
        "A": a_count,
        "T": t_count,
        "C": c_count,
        "G": g_count,
        "N": n_count,
        "GC_Content": round(gc_content, 2),
        "AT_Content": round(at_content, 2)
    }
def transcription(sequence):
    sequence = sequence.upper()
    if not validate_dna(sequence):
        raise ValueError("Invalid DNA sequence.")
    return sequence.replace('T', 'U')
def complement(sequence):
    sequence = sequence.upper()
    if not validate_dna(sequence):
        raise ValueError("Invalid DNA sequence.")
    return sequence.translate(str.maketrans('ATGCN', 'TACGN'))
def reverse_complement(sequence):
    return complement(sequence)[::-1]
def translation(sequence, stop_at_stop=False):
    sequence = sequence.upper()
    if not validate_dna(sequence):
        raise ValueError("Invalid DNA sequence.")
    codon_table = {
        "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L",
        "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
        "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*",
        "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W",
        "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
        "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
        "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
        "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
        "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
        "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
        "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K",
        "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
        "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
        "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
        "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
        "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G"
    }
    protein = []
    for i in range(0, len(sequence) - 2, 3):
        codon = sequence[i:i + 3]
        amino_acid = codon_table.get(codon, 'X')
        protein.append(amino_acid)
        if amino_acid == '*' and stop_at_stop:
            break
    return "".join(protein)
def six_frame_translation(sequence):
    sequence = sequence.upper()
    # Forward strand
    forward_frames = []
    for frame in range(3):
        protein = translation(sequence[frame:])
        forward_frames.append(protein)
    # Reverse strand
    reverse_sequence = reverse_complement(sequence)
    reverse_frames = []
    for frame in range(3):
        protein = translation(reverse_sequence[frame:])
        reverse_frames.append(protein)
    return {
       "Frame +1": forward_frames[0],
       "Frame +2": forward_frames[1],
       "Frame +3": forward_frames[2],
       "Frame -1": reverse_frames[0],
       "Frame -2": reverse_frames[1],
       "Frame -3": reverse_frames[2]
    }
def find_orfs(sequence):
    sequence = sequence.upper()
    start_codon = "ATG"
    stop_codons = {"TAA", "TAG", "TGA"}
    orfs = []
    for frame in range(3):
        for i in range(frame, len(sequence) - 2, 3):
            codon = sequence[i:i + 3]
            if codon == start_codon:
                for j in range(i + 3, len(sequence) - 2, 3):
                    stop = sequence[j:j + 3]
                    if stop in stop_codons:
                        orf_sequence = sequence[i:j + 3]
                        protein = translation(orf_sequence)
                        orfs.append({"frame": f"+{frame + 1}","start":i + 1,"end":j + 3,"length": len(orf_sequence),"sequence": orf_sequence,"protein": protein})
                        break
    return orfs                   