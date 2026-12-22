# 🧬 DNA Analyzer – Bioinformatics Tool

A Python-based desktop application designed to perform fundamental DNA sequence analysis operations through a user-friendly graphical interface.

This project was developed as part of my journey in learning **Python Programming and Bioinformatics**, with a focus on applying computational techniques to molecular biology.

## 🚀 Features

The application currently supports the following operations:

- **FASTA File Reader:** Upload and read DNA sequences from FASTA files.
- **DNA Sequence Analysis:** Calculate sequence length, nucleotide frequencies, GC content, and AT content.
- **Transcription:** Convert DNA sequences into RNA sequences.
- **Complement:** Generate the complementary DNA strand.
- **Reverse Complement:** Generate the reverse complementary DNA sequence.
- **Protein Translation:** Translate DNA sequences into amino acid sequences.
- **Stop Codon Option:** Optionally stop translation at the first stop codon.
- **Six-Frame Translation:** Translate DNA sequences in all six reading frames.
- **ORF Finder:** Identify Open Reading Frames (ORFs) in the forward DNA strand.
- **GC Content Visualization:** Display GC and AT content using graphical charts.
- **Export Results:** Save analysis results as TXT or CSV files.

## 🛠️ Technologies Used

- Python 3
- Tkinter – Graphical User Interface
- Biopython concepts – Sequence analysis fundamentals
- Matplotlib – Data visualization
- CSV – Results export
- Git & GitHub – Version control

## 📂 Project Structure

```text
DNA-Analyzer/
│
├── main.py
├── dna_analysis.py
├── fasta_reader.py
├── sample.fasta
├── sequence.fasta
├── requirements.txt
├── README.md
└── .gitignore
```

## ⚙️ Installation

### 1. Clone the repository

```bash
git clone https://github.com/HassanMohamed2/DNA-Analyzer.git
```

### 2. Navigate to the project directory

```bash
cd DNA-Analyzer
```

### 3. Install dependencies

```bash
pip install -r requirements.txt
```

### 4. Run the application

```bash
python main.py
```

## 🧪 How to Use

1. Launch the application.
2. Upload a FASTA file or manually enter a DNA sequence.
3. Select a sequence if the FASTA file contains multiple records.
4. Choose the desired analysis operation.
5. View the results in the Results section.
6. Export the results as TXT or CSV files when needed.

## 🔬 Scientific Scope and Current Limitations

- The current ORF Finder searches the forward strand in three reading frames.
- ORF detection uses ATG as the start codon and TAA, TAG, and TGA as stop codons.
- Six-frame translation includes three forward and three reverse-complement reading frames.
- Translation currently starts from the first nucleotide of the selected reading frame; it is not a complete gene prediction pipeline.
- The application is intended for educational and basic sequence-analysis purposes, not clinical or diagnostic applications.

## 🎯 Future Improvements

Planned features for future versions:

- Protein sequence analysis.
- Codon usage analysis.
- GC sliding-window analysis.
- DNA sequence validation improvements.
- More advanced ORF detection.
- BLAST integration.
- Unit testing and improved error handling.
- Enhanced graphical interface.

## 👨‍💻 Author

**Hassan Mohamed Khalil**

Biotechnology Graduate | Aspiring Bioinformatics Specialist

GitHub: [HassanMohamed2](https://github.com/HassanMohamed2)

Project Repository: [DNA Analyzer](https://github.com/HassanMohamed2/DNA-Analyzer)

---

*This project is continuously being developed and improved as part of my practical learning journey in Bioinformatics and Computational Biology.*