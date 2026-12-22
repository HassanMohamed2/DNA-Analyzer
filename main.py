
import tkinter as tk
import csv
import os

from matplotlib.figure import Figure
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg

from tkinter import ttk, filedialog, messagebox
from tkinter.scrolledtext import ScrolledText

from fasta_reader import read_fasta

from dna_analysis import (
    analyze_dna,
    transcription,
    complement,
    reverse_complement,
    translation,
    six_frame_translation,
    find_orfs
)


class DNAAnalyzer:

    def __init__(self, root):

        self.root = root
        self.root.title("DNA Analyzer - Bioinformatics Tool")
        self.root.geometry("1100x750")
        self.root.minsize(900, 600)

        self.sequences = {}

        # ==================================
        # Main Scrollable Window
        # ==================================

        main_container = ttk.Frame(self.root)
        main_container.pack(fill="both", expand=True)

        main_canvas = tk.Canvas(
            main_container,
            highlightthickness=0
        )

        main_scrollbar = ttk.Scrollbar(
            main_container,
            orient="vertical",
            command=main_canvas.yview
        )

        main_canvas.configure(
            yscrollcommand=main_scrollbar.set
        )

        main_scrollbar.pack(side="right", fill="y")
        main_canvas.pack(side="left", fill="both", expand=True)

        content_frame = ttk.Frame(main_canvas)

        canvas_window = main_canvas.create_window(
            (0, 0),
            window=content_frame,
            anchor="nw"
        )

        content_frame.bind(
            "<Configure>",
            lambda event: main_canvas.configure(
                scrollregion=main_canvas.bbox("all")
            )
        )

        main_canvas.bind(
            "<Configure>",
            lambda event: main_canvas.itemconfigure(
                canvas_window,
                width=event.width
            )
        )

        # ==================================
        # Application Header
        # ==================================

        header_frame = ttk.Frame(content_frame)
        header_frame.pack(fill="x", padx=20, pady=15)

        title_label = ttk.Label(
            header_frame,
            text="DNA Analyzer",
            font=("Arial", 22, "bold")
        )
        title_label.pack(side="left")

        version_label = ttk.Label(
            header_frame,
            text="Bioinformatics Tool | Version 1.0",
            font=("Arial", 10)
        )
        version_label.pack(side="right")

        # ==================================
        # Main Title
        # ==================================

        title = ttk.Label(
            content_frame,
            text="DNA ANALYZER",
            font=("Arial", 24, "bold")
        )
        title.pack(pady=15)

        subtitle = ttk.Label(
            content_frame,
            text="DNA Sequence Analysis Platform"
        )
        subtitle.pack()

        # ==================================
        # FASTA File Upload
        # ==================================

        upload_frame = ttk.LabelFrame(
            content_frame,
            text="FASTA File"
        )
        upload_frame.pack(fill="x", padx=20, pady=15)

        ttk.Button(
            upload_frame,
            text="Upload FASTA",
            command=self.upload_fasta
        ).pack(side="left", padx=10, pady=10)

        self.file_label = ttk.Label(
            upload_frame,
            text="No file selected"
        )
        self.file_label.pack(side="left", padx=10)

        # ==================================
        # Sequence Selection
        # ==================================

        sequence_frame = ttk.LabelFrame(
            content_frame,
            text="Sequence Selection",
            padding=10
        )
        sequence_frame.pack(fill="x", padx=20, pady=5)

        self.sequence_choice = ttk.Combobox(
            sequence_frame,
            state="readonly"
        )
        self.sequence_choice.pack(
            fill="x",
            padx=5,
            pady=5
        )

        self.sequence_choice.bind(
            "<<ComboboxSelected>>",
            self.show_sequence
        )

        # ==================================
        # DNA Sequence Input
        # ==================================

        input_frame = ttk.LabelFrame(
            content_frame,
            text="DNA Sequence Input",
            padding=10
        )
        input_frame.pack(fill="x", padx=20, pady=5)

        self.sequence_text = ScrolledText(
            input_frame,
            height=5,
            font=("Consolas", 11),
            wrap="word"
        )

        self.sequence_text.pack(
            fill="both",
            expand=True,
            padx=5,
            pady=5
        )

        # ==================================
        # Analysis Tools
        # ==================================

        self.stop_at_stop = tk.BooleanVar(value=False)

        button_frame = ttk.LabelFrame(
            content_frame,
            text="Analysis Tools",
            padding=5
        )
        button_frame.pack(fill="x", padx=20, pady=10)

        tools_canvas = tk.Canvas(
            button_frame,
            height=60,
            highlightthickness=0
        )

        horizontal_scrollbar = ttk.Scrollbar(
            button_frame,
            orient="horizontal",
            command=tools_canvas.xview
        )

        tools_canvas.configure(
            xscrollcommand=horizontal_scrollbar.set
        )

        tools_canvas.pack(fill="x", expand=True)
        horizontal_scrollbar.pack(fill="x")

        inner_frame = ttk.Frame(tools_canvas)

        tools_window = tools_canvas.create_window(
            (0, 0),
            window=inner_frame,
            anchor="nw"
        )

        inner_frame.bind(
            "<Configure>",
            lambda event: tools_canvas.configure(
                scrollregion=tools_canvas.bbox("all")
            )
        )

        buttons = [
            ("DNA Analysis", self.run_analysis),
            ("Transcription", self.run_transcription),
            ("Complement", self.run_complement),
            ("Reverse Complement", self.run_reverse),
            ("Translation", self.run_translation),
            ("Six Frame Translation", self.run_six_frame),
            ("ORF Finder", self.run_orf_finder),
            ("GC Visualization", self.run_gc_visualization)
        ]

        for button_text, command in buttons:

            ttk.Button(
                inner_frame,
                text=button_text,
                command=command
            ).pack(side="left", padx=5, pady=10)

            if button_text == "Translation":

                self.stop_checkbox = ttk.Checkbutton(
                    inner_frame,
                    text="Stop at first Stop Codon",
                    variable=self.stop_at_stop
                )

                self.stop_checkbox.pack(
                    side="left",
                    padx=5,
                    pady=10
                )

        # Export Buttons

        ttk.Button(
            inner_frame,
            text="Export TXT",
            command=self.export_txt
        ).pack(side="left", padx=5, pady=10)

        ttk.Button(
            inner_frame,
            text="Export CSV",
            command=self.export_csv
        ).pack(side="left", padx=5, pady=10)

        # ==================================
        # Results Section
        # ==================================

        result_frame = ttk.LabelFrame(
            content_frame,
            text="Results",
            padding=10
        )

        result_frame.pack(
            fill="both",
            expand=True,
            padx=20,
            pady=10
        )

        result_container = ttk.Frame(result_frame)
        result_container.pack(fill="both", expand=True)

        self.result_text = tk.Text(
            result_container,
            height=10,
            font=("Consolas", 10),
            state="disabled",
            wrap="word"
        )

        result_scrollbar = ttk.Scrollbar(
            result_container,
            orient="vertical",
            command=self.result_text.yview
        )

        self.result_text.configure(
            yscrollcommand=result_scrollbar.set
        )

        self.result_text.pack(
            side="left",
            fill="both",
            expand=True
        )

        result_scrollbar.pack(
            side="right",
            fill="y"
        )

    # ==================================
    # Upload FASTA File
    # ==================================

    def upload_fasta(self):

        file_path = filedialog.askopenfilename(
            title="Select FASTA File",
            filetypes=[
                ("FASTA files", "*.fasta *.fa *.fna"),
                ("All files", "*.*")
            ]
        )

        if not file_path:
            return

        try:

            self.sequences = read_fasta(file_path)

            if not self.sequences:
                raise ValueError("No sequences found in the file.")

            names = list(self.sequences.keys())

            self.sequence_choice["values"] = names
            self.sequence_choice.current(0)

            self.show_sequence()

            self.file_label.config(
                text=os.path.basename(file_path)
            )

            messagebox.showinfo(
                "Success",
                f"{len(names)} sequences loaded successfully."
            )

        except Exception as error:

            messagebox.showerror(
                "File Error",
                str(error)
            )

    # ==================================
    # Show Selected Sequence
    # ==================================

    def show_sequence(self, event=None):

        name = self.sequence_choice.get()

        if not name:
            return

        if name not in self.sequences:

            messagebox.showerror(
                "Error",
                "Selected sequence was not found."
            )
            return

        sequence = self.sequences[name]

        self.sequence_text.delete("1.0", tk.END)
        self.sequence_text.insert("1.0", sequence)

        self.clear_results()

    # ==================================
    # Get DNA Sequence
    # ==================================

    def get_sequence(self):

        sequence = self.sequence_text.get(
            "1.0",
            "end-1c"
        )

        sequence = "".join(sequence.split()).upper()

        if not sequence:

            messagebox.showwarning(
                "Warning",
                "Please upload or enter a DNA sequence."
            )

            return None

        return sequence

    # ==================================
    # Display Results
    # ==================================

    def show_result(self, title, result):

        self.result_text.config(state="normal")

        self.result_text.delete("1.0", tk.END)

        self.result_text.insert(
            tk.END,
            f"{title}\n" + "=" * 45 + "\n\n" + str(result)
        )

        self.result_text.config(state="disabled")

    # ==================================
    # Clear Results
    # ==================================

    def clear_results(self):

        self.result_text.config(state="normal")

        self.result_text.delete("1.0", tk.END)

        self.result_text.config(state="disabled")

    # ==================================
    # DNA Analysis
    # ==================================

    def run_analysis(self):

        sequence = self.get_sequence()

        if sequence is None:
            return

        try:

            result = analyze_dna(sequence)

            self.show_result(
                "DNA ANALYSIS",
                result
            )

        except ValueError as error:

            messagebox.showerror(
                "Analysis Error",
                str(error)
            )

    # ==================================
    # Transcription
    # ==================================

    def run_transcription(self):

        sequence = self.get_sequence()

        if sequence is None:
            return

        try:

            result = transcription(sequence)

            self.show_result(
                "TRANSCRIPTION (RNA)",
                result
            )

        except ValueError as error:

            messagebox.showerror(
                "Analysis Error",
                str(error)
            )

    # ==================================
    # Complement
    # ==================================

    def run_complement(self):

        sequence = self.get_sequence()

        if sequence is None:
            return

        try:

            result = complement(sequence)

            self.show_result(
                "COMPLEMENT",
                result
            )

        except ValueError as error:

            messagebox.showerror(
                "Analysis Error",
                str(error)
            )

    # ==================================
    # Reverse Complement
    # ==================================

    def run_reverse(self):

        sequence = self.get_sequence()

        if sequence is None:
            return

        try:

            result = reverse_complement(sequence)

            self.show_result(
                "REVERSE COMPLEMENT",
                result
            )

        except ValueError as error:

            messagebox.showerror(
                "Analysis Error",
                str(error)
            )

    # ==================================
    # Translation
    # ==================================

    def run_translation(self):

        sequence = self.get_sequence()

        if sequence is None:
            return

        try:

            stop_option = self.stop_at_stop.get()

            result = translation(
                sequence,
                stop_at_stop=stop_option
            )

            self.show_result(
                "PROTEIN TRANSLATION",
                result
            )

        except ValueError as error:

            messagebox.showerror(
                "Analysis Error",
                str(error)
            )

    # ==================================
    # Six Frame Translation
    # ==================================

    def run_six_frame(self):

        sequence = self.get_sequence()

        if sequence is None:
            return

        try:

            result = six_frame_translation(sequence)

            output = ""

            for frame, protein in result.items():

                output += f"{frame}:\n"
                output += f"{protein}\n\n"

            self.show_result(
                "SIX FRAME TRANSLATION",
                output
            )

        except ValueError as error:

            messagebox.showerror(
                "Analysis Error",
                str(error)
            )

    # ==================================
    # ORF Finder
    # ==================================

    def run_orf_finder(self):

        sequence = self.get_sequence()

        if sequence is None:
            return

        try:

            results = find_orfs(sequence)

            if not results:

                self.show_result(
                    "ORF FINDER",
                    "No ORFs found in this sequence."
                )

                return

            output = ""

            for number, orf in enumerate(results, start=1):

                output += f"ORF {number}\n"

                output += f"Reading Frame: {orf['frame']}\n"
                output += f"Start Position: {orf['start']}\n"
                output += f"End Position: {orf['end']}\n"
                output += f"Length: {orf['length']} nt\n"
                output += f"DNA Sequence: {orf['sequence']}\n"
                output += f"Protein: {orf['protein']}\n"

                output += "-" * 40 + "\n"

            self.show_result(
                "ORF FINDER",
                output
            )

        except (ValueError, KeyError) as error:

            messagebox.showerror(
                "Analysis Error",
                str(error)
            )

    # ==================================
    # GC Visualization
    # ==================================

    def run_gc_visualization(self):

        sequence = self.get_sequence()

        if sequence is None:
            return

        try:

            results = analyze_dna(sequence)

            gc_content = results["GC_Content"]
            at_content = results["AT_Content"]

            chart_window = tk.Toplevel(self.root)

            chart_window.title("GC Content Visualization")
            chart_window.geometry("600x450")

            figure = Figure(
                figsize=(6, 4),
                dpi=100
            )

            axis = figure.add_subplot(111)

            labels = ["GC Content", "AT Content"]
            values = [gc_content, at_content]

            axis.bar(labels, values)

            axis.set_title("DNA Base Composition")
            axis.set_ylabel("Percentage (%)")
            axis.set_ylim(0, 100)

            for index, value in enumerate(values):

                axis.text(
                    index,
                    value + 1,
                    f"{value:.2f}%",
                    ha="center"
                )

            figure.tight_layout()

            chart_canvas = FigureCanvasTkAgg(
                figure,
                master=chart_window
            )

            chart_canvas.draw()

            chart_canvas.get_tk_widget().pack(
                fill="both",
                expand=True
            )

        except (ValueError, KeyError) as error:

            messagebox.showerror(
                "Analysis Error",
                str(error)
            )

    # ==================================
    # Export Results as TXT
    # ==================================

    def export_txt(self):

        results = self.result_text.get(
            "1.0",
            tk.END
        ).strip()

        if not results:

            messagebox.showwarning(
                "No Results",
                "There are no results to export."
            )

            return

        file_path = filedialog.asksaveasfilename(
            defaultextension=".txt",
            filetypes=[("Text Files", "*.txt")],
            title="Save Results"
        )

        if not file_path:
            return

        try:

            with open(
                file_path,
                "w",
                encoding="utf-8"
            ) as file:

                file.write(results)

            messagebox.showinfo(
                "Export Successful",
                "Results exported successfully."
            )

        except OSError as error:

            messagebox.showerror(
                "Export Error",
                str(error)
            )

    # ==================================
    # Export Results as CSV
    # ==================================

    def export_csv(self):

        results = self.result_text.get(
            "1.0",
            tk.END
        ).strip()

        if not results:

            messagebox.showwarning(
                "No Results",
                "There are no results to export."
            )

            return

        file_path = filedialog.asksaveasfilename(
            defaultextension=".csv",
            filetypes=[("CSV Files", "*.csv")],
            title="Save Results"
        )

        if not file_path:
            return

        try:

            with open(
                file_path,
                "w",
                newline="",
                encoding="utf-8-sig"
            ) as file:

                writer = csv.writer(file)

                writer.writerow(["DNA Analyzer Results"])
                writer.writerow(["Results"])
                writer.writerow([results])

            messagebox.showinfo(
                "Export Successful",
                "CSV file exported successfully."
            )

        except OSError as error:

            messagebox.showerror(
                "Export Error",
                str(error)
            )


# ==================================
# Run Application
# ==================================

if __name__ == "__main__":

    root = tk.Tk()

    app = DNAAnalyzer(root)

    root.mainloop()
