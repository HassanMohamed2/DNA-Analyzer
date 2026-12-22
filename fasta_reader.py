def read_fasta(file_path):
    sequences = {}
    with open(file_path, 'r') as file:
        sequence_name = None
        sequence_data = []
        for line in file:
            line = line.strip()
            if not line:
                continue
            if line.startswith('>'):
                if sequence_name is not None:
                    sequences[sequence_name] = ''.join(sequence_data)
                sequence_name = line[1:]
                sequence_data = []
            else:
                sequence_data.append(line)
        if sequence_name is not None:
            sequences[sequence_name] = ''.join(sequence_data)
    return sequences