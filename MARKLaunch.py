#!/usr/bin/env python3
import os
import sys
import shutil
import subprocess
import tkinter as tk
from tkinter import ttk, filedialog, messagebox, scrolledtext
import threading
import re
import signal
from datetime import datetime

try:
    from Bio import SeqIO
except ImportError:
    messagebox.showerror("Missing Library", "Biopython is not installed.\nPlease run: pip install biopython")
    sys.exit(1)


# =============================================================================
# THEME — colors pulled from the MARK logo
# =============================================================================
class Theme:
    # Brand palette (sampled from logo)
    NAVY       = "#1B2D5C"   # Primary brand / "M" and "R"
    NAVY_DARK  = "#142346"   # Hover / pressed
    NAVY_LIGHT = "#2A4180"
    TEAL       = "#1D9CB0"   # "K" / accents
    TEAL_DARK  = "#157C8C"
    ORANGE     = "#E8742C"   # "A" / stop / call-to-action
    ORANGE_DARK= "#C45E1F"
    GREEN      = "#3FA34D"   # Success / accents
    PURPLE     = "#7A4FB5"   # Accent

    # Neutrals
    BG         = "#EEF1F7"   # App background
    CARD       = "#FFFFFF"   # Card / frame background
    CARD_ALT   = "#F7F9FC"   # Subtle zebra / inset background
    BORDER     = "#D5DCE5"
    TEXT       = "#1C2333"
    TEXT_MUTED = "#6B7280"
    LOG_BG     = "#0E1726"
    LOG_FG     = "#E6EAF2"

    # Status colors
    SCRIPT_DEF = "#1565C0"   # Blue for "script default" labels
    OVERRIDE   = "#C62828"   # Red for "custom override" labels
    DISABLED   = "#9E9E9E"

    # Platform-native fonts. "Segoe UI" only exists on Windows; on macOS/Linux
    # Tk silently substitutes a generic (often unattractive) default. Picking a
    # font that actually ships with the OS makes the whole UI look crisper.
    if sys.platform == "darwin":
        UI   = "Helvetica Neue"
        MONO = "Menlo"
    elif sys.platform.startswith("win"):
        UI   = "Segoe UI"
        MONO = "Consolas"
    else:
        UI   = "DejaVu Sans"
        MONO = "DejaVu Sans Mono"


# Help shown by the "?" beside each pipeline parameter. "used" says which pipeline reads it;
# each text says what the setting does in plain terms. Keep in step with MARK.sh / MARK-I.sh.
PARAM_HELP = {
    'VARIANT_CALLER': ("Nanopore and Illumina",
        "Which variant caller makes the calls (since v1.5).\n\n"
        "freebayes (the default): realigns the reads over each candidate region and judges whole haplotypes. It calls "
        "variants that sit in or next to homopolymer runs, such as DNA 007 460C in the 456-463 C tract, which a "
        "position-by-position caller misses on Illumina.\n\n"
        "bcftools: mpileup + call, as MARK used up to v1.2.10. It judges each position on its own. It misses 460C-type "
        "variants on Illumina reads that are noisy in a C tract, so it is not the default.\n\n"
        "both: freebayes makes the calls (the usual files and the sample report); bcftools also runs on the same final BAM "
        "through the same filters. You get, per library, bcftools' own snps and clean VCFs, a combined VCF "
        "(<library>_trimmed_snps_both_callers.vcf) in which every variant is tagged as called by both callers, freebayes "
        "only or bcftools only, and a plain-text table (<library>_caller_comparison.txt) of what each caller called. "
        "Variants found by one caller only are worth a look in the alignment. Adds well under a minute per library."),
    'TRIM_MODE': ("Nanopore and Illumina",
        "How reads are trimmed, and which reads are kept. Both modes remove the library adapters, and in "
        "both the primer bases are hard-clipped after alignment, before variant calling.\n\n"
        "standard: adapter sequences from the adapter list are cut wherever they are found, and any read "
        "long enough afterwards is kept. This was the default up to v1.2.5.\n\n"
        "exact (the default): exact amplicon trimming. A read is kept only if it carries both primers of one amplicon, "
        "with nothing but adapter outside them, and it is cut exactly at those primers. PCR by-products "
        "(primer dimers, read-through and overlap products) are removed. Libraries in which few reads "
        "carry a primer pair are listed in WARNINGS.txt; the run never stops."),
    'FASTPLONG_ADAPTER_TRIM': ("Nanopore, exact mode only",
        "0 (default): fastplong's automatic adapter trimming is off. fastplong guesses an adapter for each "
        "file and trims it plus 10 more bases; in exact mode those bases are primer, so good reads were lost "
        "(about half of them on low-quality libraries). The primer step already removes everything outside the "
        "primers.\n\n1: turn it back on, as in v1.2.5 and earlier.\n\nIgnored in standard mode, where the "
        "automatic trimming always stays on."),
    'MAX_LEN': ("Nanopore",
        "Length safeguard, the first step: nanopore reads longer than this many bases are removed. The amplicons "
        "are 144-237 bp, so this only removes very long artefacts. Illumina does not use it: its reads are at most "
        "151 bases, so a maximum can never apply."),
    'QS_MIN': ("Nanopore",
        "Reads whose mean basecaller quality (the qs score in the FASTQ header) is below this are removed. "
        "Q10 corresponds to about 90% base accuracy.\n\nReads without the score in their header (the qs:f: tag) cannot be "
        "checked: they are kept and the library is listed in WARNINGS.txt."),
    'SAFETY_QUAL': ("Nanopore and Illumina",
        "First variant filter: calls with a quality (QUAL) at or below this value are dropped. Together with "
        "MIN_DEPTH this produces the *_qual_filtered.vcf files that all later call sets start from.\n\n"
        "Since v1.4 QUAL is freebayes' score: about 20-35 per clean supporting read, so the MIN_DEPTH floor "
        "(10 reads, QUAL about 200) is the stricter filter. Values are not comparable with bcftools (v1.2.10 and earlier)."),
    'STRICT_QUAL': ("Nanopore and Illumina",
        "Final call sets: a single-nucleotide variant needs a quality (QUAL) above this value to enter the "
        "snps and clean VCFs. Raising it gives fewer, more certain calls.\n\n"
        "Since v1.4 QUAL is freebayes' score (about 20-35 per clean supporting read), so 60 corresponds to about "
        "2-3 reads and works as a backstop; depth, the one-copy genotype and the homopolymer filters do most of "
        "the work. Raising it far (e.g. 200) can drop real calls whose reads disagree in part."),
    'HET_MIN_AF': ("Nanopore and Illumina",
        "Heteroplasmy report (since v1.6). The calls come from a one-copy model, which reports the majority base at each "
        "position. To show mixtures, freebayes is run again on the final BAM in pooled-continuous mode, which gives the "
        "fraction of the reads that carry each allele, and every allele at this fraction or more (and at most 1 minus it), "
        "at depth MIN_DEPTH or more, is listed: in <library>_trimmed_heteroplasmy.vcf (fraction in INFO/HET_AF) and in a "
        "HETEROPLASMY section of the sample report, as point heteroplasmy (PHP) or length heteroplasmy (LHP).\n\n"
        "0.05 (5%) is the default. These are for review, not calls: homopolymer regions and excluded sites are marked, "
        "length heteroplasmy in C tracts is common, and a low-level allele seen in one library only should be checked in a "
        "replicate. 0 turns the report off. Needs freebayes, also when VARIANT_CALLER is bcftools."),
    'MIX_MIN_AF': ("Nanopore and Illumina",
        "Mixture check (since v1.7). In a mixture of two people, or a contaminated library, the second person's bases "
        "sit together on the same reads at the positions where the two differ; sequencing errors and DNA damage put "
        "minor bases on reads one at a time. MARK looks for minor bases at two or more positions that are linked on the "
        "same reads, and flags the library (WARNINGS.txt, a MIXTURE CHECK section in the sample report, "
        "<library>_mixture_check.tsv) when such a second haplotype is on at least this fraction of the reads covering "
        "those positions. The report gives its estimated share, its bases and its amplicons.\n\n"
        "0.02 (2%) is the default: in in-silico mixtures it flagged every library contaminated at 5% or more and most at "
        "2%, and no unmixed library. Contamination is uneven across amplicons: an amplicon with few reads of its own "
        "shows a contaminant at a higher share. 0 turns the check off."),
    'PILEUP_MAX_DEPTH': ("Nanopore and Illumina",
        "The most reads the variant caller (freebayes, since v1.4) looks at in one position; beyond that it uses a "
        "subset, and in a whole-genome pileup later positions can be left with almost no reads, so real calls "
        "are lost. 0 (the default) means no limit. If you set a limit and any position in the final BAM "
        "reaches it, the library is listed in WARNINGS.txt."),
    'MIN_DEPTH': ("Nanopore and Illumina",
        "Minimum read depth for a variant to be reported. Sites covered by fewer reads are dropped at the "
        "first variant filter (see SAFETY_QUAL). An amplicon with any position below this depth in the final "
        "BAM is also listed in WARNINGS.txt, because variants there cannot be called."),
    'MIN_LEN': ("Nanopore and Illumina",
        "Illumina: the shortest read kept. It applies to read 1 and read 2 before merging, so a pair is dropped when "
        "either read is shorter, and to the merged fragment. The final length window is MIN_LEN_POST to MAX_LEN_POST.\n\nNanopore, standard mode: the shortest read "
        "kept after adapter trimming."),
    'MIN_LEN_POST': ("Nanopore and Illumina",
        "The shortest product kept after trimming: the lower end of the final length window, the same on both "
        "platforms (default 90). In exact mode every product kept is one whole amplicon, 144-237 bp, so the window "
        "removes nothing there; in standard mode, where reads are cut at adapters, it removes short by-products."),
    'MAX_LEN_POST': ("Nanopore and Illumina",
        "The longest product kept after trimming: the upper end of the final length window, the same on both "
        "platforms (default 300). The longest amplicon is 237 bp, so longer reads are by-products such as "
        "read-through products."),
    'MIN_ALIGNED_POST': ("Nanopore and Illumina",
        "After alignment and primer clipping, every read must still align at least this many template bases. "
        "A read that aligns fewer, or whose mate did not align at all, is removed together with its mate. "
        "This catches reads that pass every length filter but hold almost no real sequence, for example an "
        "Illumina read 2 that turns to poly-G right after its primer. 30 is the default; real reads align 40 or "
        "more. An amplicon that loses 20% or more of its fragments here is listed in WARNINGS.txt."),
    'EXTRA_TRIM': ("Nanopore; Illumina in standard mode",
        "Extra bases removed from both ends of every read after adapter trimming. 0, the script default, "
        "removes nothing. Exact mode on Illumina does not use it."),
    'READQ': ("Illumina",
        "A base counts as good quality if its Phred score is at least this value (fastp). Used with "
        "UNQUAL_PCT when pairs are merged."),
    'UNQUAL_PCT': ("Illumina",
        "A read pair is dropped if more than this percentage of a read's bases are below READQ."),
}


class MitoPipelineDashboard:
    def __init__(self, root):
        self.root = root
        self.root.title("MARK v1.7.5 — Mitochondrial Amplicon Resolving Kit")
        self.root.geometry("1180x880")
        self.root.minsize(900, 620)
        self.root.configure(bg=Theme.BG)
        # Open maximized so the whole dashboard is visible without scrolling.
        self.root.after(0, self._maximize_window)

        self.script_dir = os.path.dirname(os.path.abspath(__file__))
        self.logo_image = None  # keep a reference so Tk doesn't GC it

        # State management for STOP feature
        self.current_process = None
        self.stop_requested = False

        self.dash_defaults = {
            'VARIANT_CALLER': 'freebayes',  # v1.5: freebayes (default) | bcftools | both; drop-down below
            'TRIM_MODE': 'exact',           # exact (exact amplicon trimming, default) | standard (adapter-list trimming); drop-down below
            'MAX_LEN': '1500',
            'FASTPLONG_ADAPTER_TRIM': '0',   # nanopore, TRIM_MODE=exact only: 1 = fastplong auto adapter trimming
            'QS_MIN': '10',
            'SAFETY_QUAL': '20',
            'STRICT_QUAL': '60',
            'HET_MIN_AF': '0.05',           # v1.6: heteroplasmy report; 0 = off
            'MIX_MIN_AF': '0.02',           # v1.7: mixture check (second haplotype); 0 = off
            'PILEUP_MAX_DEPTH': '0',                # v1.2.10: 0 = no limit
            'MIN_DEPTH': '10',
            'MIN_LEN': '90',
            'MIN_LEN_POST': '90',
            'MAX_LEN_POST': '300',
            'MIN_ALIGNED_POST': '30',
            'EXTRA_TRIM': '0',
            'READQ': '20',
            'UNQUAL_PCT': '40',
        }

        # parameters that take one of a fixed set of values
        self.choice_params = {'VARIANT_CALLER': ['freebayes', 'bcftools', 'both'],
                              'TRIM_MODE': ['standard', 'exact']}

        self.var_states = {}
        for var, default_val in self.dash_defaults.items():
            self.var_states[var] = {
                'entry_var': tk.StringVar(value=default_val),
                'override_var': tk.BooleanVar(value=False),
                'entry_widget': None,
                'chk_widget': None,
                'final_label': None
            }

        # Apply theme BEFORE building widgets
        self._apply_theme()

        # Build the modern header (logo + title bar)
        self._build_header()

        # Main content container
        content = tk.Frame(root, bg=Theme.BG)
        content.pack(fill='both', expand=True, padx=14, pady=(0, 10))

        # Lay the content out on a grid: the notebook (row 0) takes all the spare
        # height, while the Activity Log (row 1) stays a compact strip of a few
        # lines (it scrolls), 132 px tall. A stretching log took about a quarter of the window
        # and pushed the parameter table into a scroll.
        content.grid_rowconfigure(0, weight=1)
        content.grid_rowconfigure(1, weight=0, minsize=132)
        content.grid_columnconfigure(0, weight=1)

        # --- Notebook (row 0) ---
        self.notebook = ttk.Notebook(content, style="Brand.TNotebook")
        self.notebook.grid(row=0, column=0, sticky='nsew', pady=(0, 8))

        self.tab_pipeline = ttk.Frame(self.notebook, style="Card.TFrame")
        self.tab_post = ttk.Frame(self.notebook, style="Card.TFrame")

        self.notebook.add(self.tab_pipeline, text="  Step 1 · Run Pipeline  ")
        self.notebook.add(self.tab_post, text="  Step 2 · Post-Processing  ")

        # --- Activity Log (row 1) ---
        # Outer frame doubles as a 1px hairline border (BORDER bg + 1px padding
        # around the dark inner panel), giving the log a contained "card" look.
        log_border = tk.Frame(content, bg=Theme.BORDER)
        log_border.grid(row=1, column=0, sticky='nsew')

        log_wrap = tk.Frame(log_border, bg=Theme.LOG_BG)
        log_wrap.pack(fill='both', expand=True, padx=1, pady=1)

        log_header = tk.Frame(log_wrap, bg=Theme.NAVY, height=34)
        log_header.pack(fill='x')
        log_header.pack_propagate(False)

        # Left side: status dot + title + subtitle
        head_left = tk.Frame(log_header, bg=Theme.NAVY)
        head_left.pack(side='left', fill='y')
        self.log_status_dot = tk.Label(head_left, text="●", bg=Theme.NAVY,
                                       fg=Theme.GREEN, font=(Theme.UI, 11))
        self.log_status_dot.pack(side='left', padx=(14, 7))
        tk.Label(head_left, text="ACTIVITY LOG",
                 bg=Theme.NAVY, fg="#FFFFFF",
                 font=(Theme.UI, 9, "bold")).pack(side='left')
        tk.Label(head_left, text="real-time pipeline output",
                 bg=Theme.NAVY, fg="#9DB0CC",
                 font=(Theme.UI, 8, "italic")).pack(side='left', padx=8)

        # Right side: a clickable "Clear" control
        clear_btn = tk.Label(log_header, text="Clear  ✕", bg=Theme.NAVY,
                             fg="#9DB0CC", font=(Theme.UI, 8, "bold"),
                             cursor="hand2")
        clear_btn.pack(side='right', padx=14)
        clear_btn.bind("<Button-1>", lambda _e: self.clear_log())
        clear_btn.bind("<Enter>", lambda _e: clear_btn.config(fg="#FFFFFF"))
        clear_btn.bind("<Leave>", lambda _e: clear_btn.config(fg="#9DB0CC"))

        # Thin teal accent line under the header
        tk.Frame(log_wrap, bg=Theme.TEAL, height=2).pack(fill='x')

        self.log_text = scrolledtext.ScrolledText(
            log_wrap, height=3, state='disabled',
            font=(Theme.MONO, 9),
            bg=Theme.LOG_BG, fg=Theme.LOG_FG,
            insertbackground=Theme.LOG_FG,
            relief='flat', borderwidth=0,
            padx=12, pady=8
        )
        self.log_text.pack(fill='both', expand=True)

        # Colour tags for timestamps and message severity.
        self.log_text.tag_configure("time", foreground="#5C6B85")
        self.log_text.tag_configure("success", foreground="#5BD66E")
        self.log_text.tag_configure("warn", foreground="#F0A44B")
        self.log_text.tag_configure("error", foreground="#FF6B6B")

        self.init_pipeline_tab()
        self.init_postproc_tab()

        # When the user switches tabs, force a scrollregion recompute on every
        # scrollable canvas — geometry only finalizes once a tab is shown.
        def _on_tab_changed(_event=None):
            for c in getattr(self, "_scroll_canvases", []):
                try:
                    c.update_idletasks()
                    bbox = c.bbox('all')
                    if bbox:
                        c.configure(scrollregion=(0, 0, bbox[2], bbox[3] + 4))
                except tk.TclError:
                    pass
        self.notebook.bind('<<NotebookTabChanged>>', _on_tab_changed)

        # Surface header/logo status now that the log widget exists.
        if getattr(self, "_logo_status", None):
            self.log(self._logo_status)

        self.refresh_config_ui()

    # =========================================================================
    # WINDOW SIZING
    # =========================================================================
    def _maximize_window(self):
        """Open the dashboard maximized in a cross-platform way."""
        try:
            self.root.update_idletasks()
            if sys.platform.startswith("win"):
                self.root.state("zoomed")
            elif sys.platform == "darwin":
                # macOS has no 'zoomed' state for Tk; size to the screen and
                # leave a small margin for the menu bar / Dock.
                sw = self.root.winfo_screenwidth()
                sh = self.root.winfo_screenheight()
                self.root.geometry(f"{sw}x{sh - 80}+0+30")
            else:
                try:
                    self.root.attributes("-zoomed", True)
                except tk.TclError:
                    sw = self.root.winfo_screenwidth()
                    sh = self.root.winfo_screenheight()
                    self.root.geometry(f"{sw}x{sh - 60}+0+0")
        except Exception:
            pass

    # =========================================================================
    # THEME / STYLE
    # =========================================================================
    def _apply_theme(self):
        style = ttk.Style()
        # 'clam' gives us the most styling control across platforms
        try:
            style.theme_use('clam')
        except tk.TclError:
            pass

        # --- Base frames ---
        style.configure("TFrame", background=Theme.BG)
        style.configure("Card.TFrame", background=Theme.CARD)
        style.configure("Header.TFrame", background=Theme.NAVY)

        # --- Labels ---
        style.configure("TLabel", background=Theme.BG, foreground=Theme.TEXT,
                        font=(Theme.UI, 10))
        style.configure("Card.TLabel", background=Theme.CARD, foreground=Theme.TEXT,
                        font=(Theme.UI, 10))
        style.configure("Muted.TLabel", background=Theme.CARD, foreground=Theme.TEXT_MUTED,
                        font=(Theme.UI, 9, "italic"))
        style.configure("FieldLabel.TLabel", background=Theme.CARD, foreground=Theme.TEXT,
                        font=(Theme.UI, 10))
        style.configure("Bold.TLabel", background=Theme.CARD, foreground=Theme.NAVY,
                        font=(Theme.UI, 10, "bold"))

        # --- LabelFrame (cards) ---
        style.configure("Card.TLabelframe", background=Theme.CARD,
                        bordercolor=Theme.BORDER, relief='solid', borderwidth=1,
                        padding=12)
        style.configure("Card.TLabelframe.Label", background=Theme.CARD,
                        foreground=Theme.NAVY, font=(Theme.UI, 10, "bold"))

        # --- Notebook ---
        style.configure("Brand.TNotebook", background=Theme.BG, borderwidth=0,
                        tabmargins=[2, 8, 2, 0])
        style.configure("Brand.TNotebook.Tab",
                        padding=[22, 11],
                        font=(Theme.UI, 11, "bold"),
                        background="#DCE3EE",
                        foreground=Theme.TEXT_MUTED,
                        borderwidth=0)
        style.map("Brand.TNotebook.Tab",
                  background=[("selected", Theme.CARD),
                              ("active", "#E8EDF5")],
                  foreground=[("selected", Theme.NAVY),
                              ("active", Theme.NAVY)])

        # --- Entries ---
        style.configure("TEntry",
                        fieldbackground=Theme.CARD,
                        bordercolor=Theme.BORDER,
                        lightcolor=Theme.BORDER,
                        darkcolor=Theme.BORDER,
                        foreground=Theme.TEXT,
                        padding=5)
        style.map("TEntry",
                  bordercolor=[("focus", Theme.TEAL)],
                  lightcolor=[("focus", Theme.TEAL)],
                  darkcolor=[("focus", Theme.TEAL)])

        # --- Default Button (secondary / browse) ---
        style.configure("TButton",
                        font=(Theme.UI, 9),
                        background="#E8EDF5",
                        foreground=Theme.NAVY,
                        bordercolor=Theme.BORDER,
                        focusthickness=0,
                        padding=(10, 5),
                        relief='flat')
        style.map("TButton",
                  background=[("active", "#D5DEEC"), ("pressed", "#C2CDE0")],
                  foreground=[("active", Theme.NAVY), ("disabled", Theme.DISABLED)])

        # --- Primary action button (navy) ---
        style.configure("Primary.TButton",
                        font=(Theme.UI, 10, "bold"),
                        background=Theme.NAVY,
                        foreground="#FFFFFF",
                        padding=(18, 11),
                        relief='flat',
                        focusthickness=0,
                        borderwidth=0)
        style.map("Primary.TButton",
                  background=[("active", Theme.NAVY_DARK),
                              ("pressed", Theme.NAVY_DARK),
                              ("disabled", "#B6BFD0")],
                  foreground=[("disabled", "#FFFFFF")])

        # --- Secondary action (teal) ---
        style.configure("Accent.TButton",
                        font=(Theme.UI, 10, "bold"),
                        background=Theme.TEAL,
                        foreground="#FFFFFF",
                        padding=(18, 11),
                        relief='flat',
                        focusthickness=0,
                        borderwidth=0)
        style.map("Accent.TButton",
                  background=[("active", Theme.TEAL_DARK),
                              ("pressed", Theme.TEAL_DARK),
                              ("disabled", "#B7D5DC")],
                  foreground=[("disabled", "#FFFFFF")])

        # --- Stop button (orange) ---
        style.configure("Danger.TButton",
                        font=(Theme.UI, 10, "bold"),
                        background=Theme.ORANGE,
                        foreground="#FFFFFF",
                        padding=(18, 11),
                        relief='flat',
                        focusthickness=0,
                        borderwidth=0)
        style.map("Danger.TButton",
                  background=[("active", Theme.ORANGE_DARK),
                              ("pressed", Theme.ORANGE_DARK),
                              ("disabled", "#E8C8B5")],
                  foreground=[("disabled", "#FFFFFF")])

        # --- Step button (small accent, used in post-processing) ---
        style.configure("Step.TButton",
                        font=(Theme.UI, 9, "bold"),
                        background=Theme.GREEN,
                        foreground="#FFFFFF",
                        padding=(12, 6),
                        relief='flat',
                        focusthickness=0,
                        borderwidth=0)
        style.map("Step.TButton",
                  background=[("active", "#358A41"),
                              ("pressed", "#358A41")])

        # --- Checkbutton ---
        style.configure("TCheckbutton",
                        background=Theme.CARD,
                        foreground=Theme.TEXT,
                        focuscolor=Theme.CARD)
        style.map("TCheckbutton",
                  background=[("active", Theme.CARD)])

        # --- Progress bar ---
        style.configure("Brand.Horizontal.TProgressbar",
                        troughcolor="#E2E7F0",
                        bordercolor="#E2E7F0",
                        background=Theme.TEAL,
                        lightcolor=Theme.TEAL,
                        darkcolor=Theme.TEAL,
                        thickness=22)

        # Teal percentage readout that sits beside the progress status text.
        style.configure("Pct.TLabel", background=Theme.CARD, foreground=Theme.TEAL,
                        font=(Theme.UI, 11, "bold"))

    # =========================================================================
    # HEADER (logo + title bar)
    # =========================================================================
    def _build_header(self):
        header = tk.Frame(self.root, bg=Theme.NAVY, height=110)
        header.pack(fill='x', side='top')
        header.pack_propagate(False)

        # Find the logo. Search several locations and a few common filenames so the
        # user doesn't have to rename anything.
        candidate_names = [
            "mark_icon_dark.png",            # v1.7.3: the symbol, drawn for the navy header
            "mark_logo.png", "MARK_logo.png", "mark.png", "MARK.png", "logo.png",
            "F0B5C749-F261-4A31-B164-D580FF584E28.png",
        ]
        candidate_dirs = [
            self.script_dir,
            os.getcwd(),
            os.path.join(self.script_dir, "assets"),
            os.path.join(self.script_dir, "resources"),
        ]
        logo_path = None
        for d in candidate_dirs:
            for name in candidate_names:
                p = os.path.join(d, name)
                if os.path.exists(p):
                    logo_path = p
                    break
            if logo_path:
                break

        logo_loaded = False
        load_error = None

        if logo_path:
            try:
                # Prefer Pillow — clean resizing and PNG transparency support.
                try:
                    from PIL import Image, ImageTk
                    img = Image.open(logo_path).convert("RGBA")
                    target_h = 90
                    ratio = target_h / img.height
                    target_w = int(img.width * ratio)
                    img = img.resize((target_w, target_h), Image.LANCZOS)
                    bg = Image.new("RGBA", img.size, Theme.NAVY)
                    bg.paste(img, (0, 0), img)
                    self.logo_image = ImageTk.PhotoImage(bg)
                except ImportError:
                    # Fallback: native Tk. Note: tk.PhotoImage only handles PNGs
                    # on Tk 8.6+; some platforms still fail on certain PNGs.
                    # Scale to the same target height as the Pillow branch above —
                    # subsample only takes integer factors, so this lands close to
                    # target_h rather than exactly on it.
                    self.logo_image = tk.PhotoImage(file=logo_path)
                    h = self.logo_image.height()
                    if h > 90:
                        factor = max(1, round(h / 90))
                        self.logo_image = self.logo_image.subsample(factor, factor)

                tk.Label(header, image=self.logo_image, bg=Theme.NAVY,
                         borderwidth=0).pack(side='left', padx=(18, 10), pady=8)
                logo_loaded = True
                # Defer the log call until after self.log_text exists — store and emit later.
                self._logo_status = f"Logo loaded from: {logo_path}"
            except Exception as e:
                load_error = f"{type(e).__name__}: {e}"
                self._logo_status = (
                    f"Logo found at {logo_path} but failed to load ({load_error}). "
                    "Tip: pip install Pillow"
                )
        else:
            self._logo_status = (
                "Logo not found. Place 'mark_logo.png' next to this script "
                f"(searched: {self.script_dir})."
            )

        # Text block on the right of the logo
        text_block = tk.Frame(header, bg=Theme.NAVY)
        text_block.pack(side='left', padx=(6 if logo_loaded else 22, 0), pady=14)

        # Brand wordmark (text fallback if no logo)
        if not logo_loaded:
            brand = tk.Frame(text_block, bg=Theme.NAVY)
            brand.pack(anchor='w')
            tk.Label(brand, text="M", bg=Theme.NAVY, fg="#FFFFFF",
                     font=(Theme.UI, 28, "bold")).pack(side='left')
            tk.Label(brand, text="A", bg=Theme.NAVY, fg=Theme.ORANGE,
                     font=(Theme.UI, 28, "bold")).pack(side='left')
            tk.Label(brand, text="R", bg=Theme.NAVY, fg="#FFFFFF",
                     font=(Theme.UI, 28, "bold")).pack(side='left')
            tk.Label(brand, text="K", bg=Theme.NAVY, fg=Theme.TEAL,
                     font=(Theme.UI, 28, "bold")).pack(side='left')

        tk.Label(text_block,
                 text="Mitochondrial Amplicon Resolving Kit",
                 bg=Theme.NAVY, fg="#FFFFFF",
                 font=(Theme.UI, 14, "bold")).pack(anchor='w')
        tk.Label(text_block,
                 text="ONT / Illumina mitochondrial sequencing pipeline   ·   v1.7.5",
                 bg=Theme.NAVY, fg="#9DB0CC",
                 font=(Theme.UI, 9)).pack(anchor='w', pady=(2, 0))

        # Right-side status pill
        right = tk.Frame(header, bg=Theme.NAVY)
        right.pack(side='right', padx=22)
        tk.Label(right, text="Dashboard",
                 bg=Theme.NAVY, fg="#9DB0CC",
                 font=(Theme.UI, 8, "bold")).pack(anchor='e')
        self.status_pill = tk.Label(right, text="● Ready",
                                    bg=Theme.NAVY, fg=Theme.GREEN,
                                    font=(Theme.UI, 10, "bold"))
        self.status_pill.pack(anchor='e', pady=(2, 0))

        # Thin accent stripe under the header
        stripe = tk.Frame(self.root, bg=Theme.TEAL, height=3)
        stripe.pack(fill='x', side='top')

    # =========================================================================
    # LOGGING / PROGRESS / UI STATE
    # =========================================================================
    def log(self, message):
        self.root.after(0, self._log_internal, message)
        print(message)

    def _log_internal(self, message):
        self.log_text.config(state='normal')
        # Dim timestamp prefix for every line.
        ts = datetime.now().strftime("%H:%M:%S")
        self.log_text.insert(tk.END, f"{ts}  ", ("time",))
        # Colour the message by a few simple severity keywords.
        low = message.lower()
        if any(k in low for k in ("error", "fail", "✗", "missing", "could not", "not found")):
            tag = "error"
        elif "warn" in low:
            tag = "warn"
        elif any(k in low for k in ("complete", "success", "done", "finished", "✓", "loaded")):
            tag = "success"
        else:
            tag = None
        self.log_text.insert(tk.END, message + "\n", (tag,) if tag else ())
        self.log_text.see(tk.END)
        self.log_text.config(state='disabled')

    def clear_log(self):
        """Wipe the activity log (triggered by the header's Clear control)."""
        self.log_text.config(state='normal')
        self.log_text.delete('1.0', tk.END)
        self.log_text.config(state='disabled')

    def safe_show_info(self, title, message):
        self.root.after(0, lambda: messagebox.showinfo(title, message))

    def safe_show_warning(self, title, message):
        self.root.after(0, lambda: messagebox.showwarning(title, message))

    @staticmethod
    def _run_warnings(folder):
        """The warnings of a run, one line each, from its WARNINGS.txt (empty list if there is none)."""
        path = os.path.join(folder or "", "WARNINGS.txt")
        if not folder or not os.path.isfile(path):
            return []
        out = []
        with open(path) as fh:
            rows = [l.rstrip("\n").split("\t") for l in fh if l.strip() and not l.startswith("#")]
        for c in rows[1:]:
            if len(c) >= 5:
                where = c[0] if c[2] in ("", "all") else f"{c[0]} {c[2]}"
                out.append(f"• {where}: {c[1]} ({c[3]}; flag level {c[4]})")
        return out

    def _finish_message(self, folder, title, done_text):
        """Final pop-up: a warning listing WARNINGS.txt when the run has any, otherwise the usual message."""
        warns = self._run_warnings(folder)
        if not warns:
            self.safe_show_info(title, done_text)
            return
        shown = warns[:12] + ([f"... and {len(warns) - 12} more"] if len(warns) > 12 else [])
        self.log(f"Run finished WITH {len(warns)} WARNING(S) - see {os.path.join(folder, 'WARNINGS.txt')}")
        self.update_progress_ui(1, 1, custom_text=f"Finished with {len(warns)} warning(s) - see WARNINGS.txt")
        where = done_text.split("\n", 1)[1] if "\n" in done_text else f"Folder: {folder}"
        self.safe_show_warning(f"{title} - finished with {len(warns)} warning(s)",
                               f"The run finished, with {len(warns)} warning(s). "
                               + ("Some libraries were NOT PROCESSED and have no results." if any("NOT PROCESSED" in w for w in warns)
                                  else "Every library was processed, but check these before using the results.") + "\n\n" + "\n".join(shown) +
                               f"\n\nDetails: {os.path.join(folder, 'WARNINGS.txt')}\n{where}")

    def safe_show_error(self, title, message):
        self.root.after(0, lambda: messagebox.showerror(title, message))

    def update_progress_ui(self, current, total, text_prefix="Processing", custom_text=None):
        def _update():
            if total > 0:
                self.progress_bar['maximum'] = total
                self.progress_bar['value'] = current

                pct = int(min(max(current / total, 0), 1) * 100)
                self.progress_pct.set(f"{pct}%")

                if custom_text:
                    self.progress_var.set(custom_text)
                elif current == 0:
                    self.progress_var.set(f"Initializing... Found {total} samples.")
                elif current >= total:
                    if text_prefix == "Finished":
                        self.progress_var.set("Complete!")
                    else:
                        self.progress_var.set("Finishing up...")
                else:
                    display_num = current if current > 0 else 1
                    self.progress_var.set(f"{text_prefix}: Sample {display_num} of {total}")
            else:
                self.progress_bar.stop()
                self.progress_pct.set("")
                self.progress_var.set(custom_text if custom_text else f"{text_prefix}...")

        self.root.after(0, _update)

    def set_ui_state(self, is_running):
        """Disables run buttons and enables stop button while active."""

        def _update():
            run_state = 'disabled' if is_running else 'normal'
            stop_state = 'normal' if is_running else 'disabled'

            self.btn_run_only.config(state=run_state)
            self.btn_run_auto.config(state=run_state)
            self.btn_stop.config(state=stop_state)

            # Reflect the running state in the log dot and header status pill.
            if getattr(self, "log_status_dot", None):
                self.log_status_dot.config(fg=Theme.ORANGE if is_running else Theme.GREEN)
            if getattr(self, "status_pill", None):
                self.status_pill.config(
                    text="● Running" if is_running else "● Ready",
                    fg=Theme.ORANGE if is_running else Theme.GREEN)

        self.root.after(0, _update)

    def count_input_files(self, folder):
        if not os.path.exists(folder): return 0
        if os.path.isfile(folder): return 1

        r1_count = 0
        se_count = 0
        valid_subdirs = 0

        for f in os.listdir(folder):
            path = os.path.join(folder, f)
            if os.path.isdir(path):
                if f.startswith("barcode"):
                    valid_subdirs += 1
                elif any(file.lower().endswith(('.fastq', '.fastq.gz', '.fq', '.fq.gz')) for file in os.listdir(path)):
                    valid_subdirs += 1
                continue

            f_lower = f.lower()
            if f_lower.endswith(('.fastq', '.fastq.gz', '.fq', '.fq.gz')):
                if '_r1' in f_lower or '.r1' in f_lower or re.search(r'_1\.f(?:ast)?q', f_lower):
                    r1_count += 1
                elif '_r2' in f_lower or '.r2' in f_lower or re.search(r'_2\.f(?:ast)?q', f_lower):
                    continue
                else:
                    se_count += 1

        total_samples = max(r1_count + se_count, valid_subdirs)
        return total_samples if total_samples > 0 else 1

    def get_def_path(self, filename):
        return os.path.join(self.script_dir, filename)

    def find_freebayes(self):
        """freebayes from PATH, else from a conda environment named mark_fb (the MARK.sh / MARK-I.sh search)."""
        hit = shutil.which('freebayes')
        if hit:
            return hit
        home = os.path.expanduser('~')
        bases = [os.path.dirname(sys.prefix), sys.prefix + '/envs', os.path.dirname(os.path.dirname(os.environ.get('CONDA_EXE', '/x/x'))) + '/envs',
                 f'{home}/miniforge3/envs', f'{home}/miniconda3/envs', f'{home}/anaconda3/envs',
                 '/opt/homebrew/anaconda3/envs', '/opt/anaconda3/envs']
        for b in bases:
            p = os.path.join(b, 'mark_fb', 'bin', 'freebayes')
            if os.access(p, os.X_OK):
                return p
        return None

    def parse_script_defaults(self, script_path):
        script_defaults = {}
        if not os.path.exists(script_path): return script_defaults
        try:
            with open(script_path, 'r', encoding='utf-8') as f:
                content = f.read()
            for var in self.dash_defaults.keys():
                pattern_fallback = rf'{var}="?\$\{{{var}:-(?P<val>[^}}]+)\}}"?\s*'
                pattern_hardcoded = rf'^\s*{var}="?(?P<val>[^"\n$]+)"?\s*(?:#.*)?$'
                match_fall = re.search(pattern_fallback, content)
                if match_fall:
                    script_defaults[var] = match_fall.group('val')
                else:
                    match_hard = re.search(pattern_hardcoded, content, re.MULTILINE)
                    if match_hard:
                        script_defaults[var] = match_hard.group('val') + " (Hardcoded)"
        except Exception as e:
            self.log(f"Error parsing script defaults: {e}")
        return script_defaults

    # =========================================================================
    # SCROLLABLE TAB HELPER
    # =========================================================================
    def _make_scrollable_tab(self, parent):
        """
        Wrap a tab's contents in a vertically scrollable canvas.

        This version forces wheel/trackpad scrolling through a custom Tk bindtag
        that is inserted ahead of normal widget/class bindings. That is important
        on macOS because ttk widgets can consume <MouseWheel> before root-level
        or bind_all handlers ever see the event.
        """
        container = tk.Frame(parent, bg=Theme.CARD)
        container.pack(fill='both', expand=True)

        canvas = tk.Canvas(container, bg=Theme.CARD, highlightthickness=0, borderwidth=0)
        vscroll = ttk.Scrollbar(container, orient='vertical', command=canvas.yview)
        canvas.configure(yscrollcommand=vscroll.set)

        canvas.pack(side='left', fill='both', expand=True)
        vscroll.pack(side='right', fill='y')

        inner = tk.Frame(canvas, bg=Theme.CARD)
        inner_id = canvas.create_window((0, 0), window=inner, anchor='nw')

        canvas._is_scroll_canvas = True
        inner._parent_scroll_canvas = canvas

        if not hasattr(self, "_scroll_canvases"):
            self._scroll_canvases = []
        self._scroll_canvases.append(canvas)

        def _activate_canvas(_event=None, c=canvas):
            self._active_wheel_canvas = c

        canvas.bind('<Enter>', _activate_canvas, add='+')
        inner.bind('<Enter>', _activate_canvas, add='+')

        def _on_canvas_configure(event):
            try:
                canvas.itemconfigure(inner_id, width=event.width)
                self.root.after_idle(_update_scrollregion)
            except tk.TclError:
                pass
        canvas.bind('<Configure>', _on_canvas_configure, add='+')

        def _update_scrollregion(_event=None):
            try:
                inner.update_idletasks()
                bbox = canvas.bbox('all')
                if bbox:
                    canvas.configure(
                        scrollregion=(0, 0, max(bbox[2], canvas.winfo_width()), bbox[3] + 80)
                    )
            except tk.TclError:
                pass

        def _apply_scroll_bindtags(widget=None):
            """Attach the dashboard scroll bindtag to every non-text child widget."""
            if widget is None:
                widget = inner
            try:
                cls = widget.winfo_class()
                if cls not in ('Text', 'ScrolledText'):
                    tags = list(widget.bindtags())
                    tag = 'MARKDashboardScroll'
                    if tag in tags:
                        tags.remove(tag)
                    widget.bindtags((tag, *tags))
            except tk.TclError:
                return
            for child in widget.winfo_children():
                _apply_scroll_bindtags(child)

        def _refresh_everything(_event=None):
            _update_scrollregion()
            self.root.after_idle(_apply_scroll_bindtags)

        inner.bind('<Configure>', _refresh_everything, add='+')
        canvas.bind('<Map>', lambda e: self.root.after_idle(_refresh_everything), add='+')
        canvas.bind('<Visibility>', lambda e: self.root.after_idle(_refresh_everything), add='+')

        if not getattr(self, "_wheel_handler_installed", False):
            self._install_global_wheel_handler()
            self._wheel_handler_installed = True

        # Apply several times because some controls are created after the tab
        # frame itself exists.
        for delay in (50, 250, 750, 1500, 3000):
            self.root.after(delay, _refresh_everything)

        inner.refresh_scroll_bindings = _refresh_everything
        return inner

    def _install_global_wheel_handler(self):
        """
        Wheel/trackpad scrolling for all scrollable dashboard tabs.

        Two layers are used:
        1. A custom bindtag added to child widgets inside scrollable tabs. This
           fires before widget/class bindings and prevents ttk widgets from
           swallowing trackpad events.
        2. Root-level fallbacks for events that originate from empty canvas space
           or unusual platform-specific widgets.
        """
        self._wheel_accum = 0.0
        self._active_wheel_canvas = None

        def _active_scroll_canvas():
            try:
                active_tab = self.notebook.nametowidget(self.notebook.select())
            except Exception:
                active_tab = None
            for c in getattr(self, "_scroll_canvases", []):
                try:
                    if active_tab is None or str(c).startswith(str(active_tab)):
                        return c
                except Exception:
                    continue
            return None

        def _can_scroll(canvas):
            try:
                bbox = canvas.bbox('all')
                if bbox is None:
                    return False
                return (bbox[3] - bbox[1]) > canvas.winfo_height()
            except tk.TclError:
                return False

        def _scroll(canvas, units):
            try:
                if canvas is None or units == 0 or not _can_scroll(canvas):
                    return "break"
                canvas.yview_scroll(units, 'units')
                return "break"
            except tk.TclError:
                return "break"

        def _wheel_units(event):
            delta = getattr(event, 'delta', 0)
            if delta == 0:
                return 0

            # Windows wheels often use +/-120. macOS trackpads often send small
            # integer deltas. Convert both into canvas units and accumulate the
            # small trackpad deltas so a light gesture still moves the page.
            if abs(delta) >= 120:
                return -int(delta / 120)
            if abs(delta) >= 2:
                return -1 if delta > 0 else 1

            self._wheel_accum += -delta
            units = int(self._wheel_accum)
            if units != 0:
                self._wheel_accum -= units
            return units

        def _target_canvas(event=None):
            # Always scroll the visible dashboard tab. This is the behaviour the
            # UI needs: when the pointer is anywhere on the page, the page scrolls.
            return _active_scroll_canvas() or getattr(self, "_active_wheel_canvas", None)

        def _on_mousewheel(event):
            if getattr(self, '_dialog_open', False):
                return
            return _scroll(_target_canvas(event), _wheel_units(event))

        def _on_linux_up(event):
            if getattr(self, '_dialog_open', False):
                return
            return _scroll(_target_canvas(event), -3)

        def _on_linux_down(event):
            if getattr(self, '_dialog_open', False):
                return
            return _scroll(_target_canvas(event), 3)

        def _key_scroll(units):
            return _scroll(_active_scroll_canvas(), units)

        def _safe_key(units):
            def handler(_event):
                focused = self.root.focus_get()
                if focused is not None:
                    try:
                        cls = focused.winfo_class()
                        if cls in ('Entry', 'TEntry', 'Text', 'ScrolledText', 'TCombobox'):
                            return
                    except tk.TclError:
                        pass
                return _key_scroll(units)
            return handler

        # Bind to the custom tag that is inserted into every child widget inside
        # each scrollable tab. This is the key fix for macOS trackpads.
        self.root.bind_class('MARKDashboardScroll', '<MouseWheel>', _on_mousewheel)
        self.root.bind_class('MARKDashboardScroll', '<Button-4>', _on_linux_up)
        self.root.bind_class('MARKDashboardScroll', '<Button-5>', _on_linux_down)

        # Fallbacks for empty canvas/background areas and platform edge cases.
        self.root.bind_all('<MouseWheel>', _on_mousewheel, add='+')
        self.root.bind_all('<Button-4>', _on_linux_up, add='+')
        self.root.bind_all('<Button-5>', _on_linux_down, add='+')

        self.root.bind_all('<Prior>', _safe_key(-5), add='+')
        self.root.bind_all('<Next>', _safe_key(5), add='+')
        self.root.bind_all('<Home>', _safe_key(-999), add='+')
        self.root.bind_all('<End>', _safe_key(999), add='+')

    # =========================================================================
    # TAB 1: MAIN PIPELINE
    # =========================================================================
    def init_pipeline_tab(self):
        # Scrollable container — content can exceed window height.
        scroll_inner = self._make_scrollable_tab(self.tab_pipeline)
        self._pipeline_scroll_inner = scroll_inner  # for re-applying scroll tags
        # Padded host frame for the actual sections.
        outer = tk.Frame(scroll_inner, bg=Theme.CARD)
        outer.pack(fill='both', expand=True, padx=14, pady=14)

        # -- 1. Pipeline script ----
        script_frame = ttk.LabelFrame(outer, text="  1. Pipeline Script  ",
                                      style="Card.TLabelframe")
        script_frame.pack(fill='x', pady=(0, 10))
        script_frame.columnconfigure(1, weight=1)

        ttk.Label(script_frame, text="Pipeline Script (.sh):",
                  style="FieldLabel.TLabel").grid(row=0, column=0, sticky='e', padx=6, pady=8)
        self.script_path = tk.StringVar(value=self.get_def_path("MARK.sh"))
        ttk.Entry(script_frame, textvariable=self.script_path).grid(row=0, column=1, sticky='ew', padx=6)
        ttk.Button(script_frame, text="Browse & Load",
                   command=self.browse_script).grid(row=0, column=2, padx=6)

        # -- Two-column body: parameters on the left, I/O + run on the right.
        # This keeps the whole Step-1 view inside one screen height.
        columns = tk.Frame(outer, bg=Theme.CARD)
        columns.pack(fill='both', expand=True)
        columns.columnconfigure(0, weight=3, uniform='cols')
        columns.columnconfigure(1, weight=2, uniform='cols')
        columns.rowconfigure(0, weight=1)

        left_col = tk.Frame(columns, bg=Theme.CARD)
        left_col.grid(row=0, column=0, sticky='nsew', padx=(0, 7))
        right_col = tk.Frame(columns, bg=Theme.CARD)
        right_col.grid(row=0, column=1, sticky='nsew', padx=(7, 0))

        # -- 2. Parameter configuration ----
        self.config_frame = ttk.LabelFrame(left_col, text="  2. Parameter Configuration  ",
                                           style="Card.TLabelframe")
        self.config_frame.pack(fill='both', expand=True)

        btn_frame = tk.Frame(self.config_frame, bg=Theme.CARD)
        btn_frame.pack(fill='x', pady=(0, 6))
        ttk.Button(btn_frame, text="Reset to Script Defaults",
                   command=self.set_all_script_defaults).pack(side='left')
        ttk.Label(btn_frame,
                  text="Tick a row to override the script's default value.",
                  style="Muted.TLabel").pack(side='left', padx=14)

        self.grid_frame = tk.Frame(self.config_frame, bg=Theme.CARD)
        self.grid_frame.pack(fill='x', pady=(4, 0))

        # -- 3. Input & output ----
        io_frame = ttk.LabelFrame(right_col, text="  3. Input & Output Selection  ",
                                  style="Card.TLabelframe")
        io_frame.pack(fill='x', pady=(0, 10))
        io_frame.columnconfigure(1, weight=1)

        def row_entry(parent, r, label, var, browse_cmd, kind='file', filetypes=None):
            ttk.Label(parent, text=label, style="FieldLabel.TLabel").grid(
                row=r, column=0, sticky='e', padx=6, pady=5)
            ttk.Entry(parent, textvariable=var).grid(row=r, column=1, sticky='ew', padx=6, pady=5)
            ttk.Button(parent, text="Browse", command=browse_cmd).grid(
                row=r, column=2, padx=6, pady=5)

        self.ref_path = tk.StringVar(value=self.get_def_path("linearized_mtdna.fasta"))
        row_entry(io_frame, 0, "Linear Ref (FASTA):", self.ref_path,
                  lambda: self.browse_file(self.ref_path, [("FASTA", "*.fasta *.fa")]))

        self.bed_path = tk.StringVar(value=self.get_def_path("linearized_regions.bed"))
        row_entry(io_frame, 1, "Regions BED:", self.bed_path,
                  lambda: self.browse_file(self.bed_path, [("BED", "*.bed")]))

        self.adapter_path = tk.StringVar(value=self.default_adapter_for(self.script_path.get()))
        row_entry(io_frame, 2, "Adapter File:", self.adapter_path,
                  lambda: self.browse_file(self.adapter_path, [("Text", "*.txt")]))

        self.input_folder = tk.StringVar()
        ttk.Label(io_frame, text="Input FASTQ (File/Folder):", style="FieldLabel.TLabel").grid(
            row=3, column=0, sticky='e', padx=6, pady=5)
        ttk.Entry(io_frame, textvariable=self.input_folder).grid(row=3, column=1, sticky='ew', padx=6, pady=5)
        
        btn_frame_io = tk.Frame(io_frame, bg=Theme.CARD)
        btn_frame_io.grid(row=3, column=2, padx=6, pady=5, sticky='w')
        ttk.Button(btn_frame_io, text="File", width=6, command=lambda: self.browse_file(self.input_folder, [("FASTQ", "*.fastq *.fq *.fastq.gz *.fq.gz"), ("All Files", "*")])).pack(side='left', padx=(0, 2))
        ttk.Button(btn_frame_io, text="Folder", width=8, command=lambda: self.browse_folder(self.input_folder)).pack(side='left')

        self.output_folder = tk.StringVar()
        row_entry(io_frame, 4, "Output Base Dir:", self.output_folder,
                  lambda: self.browse_folder(self.output_folder))
        ttk.Label(io_frame,
                  text="Optional — if left empty, outputs are saved next to the input folder.",
                  style="Muted.TLabel").grid(row=5, column=1, sticky='w', padx=6, pady=(0, 6))

        ttk.Label(io_frame, text="Custom Run Name:",
                  style="FieldLabel.TLabel").grid(row=6, column=0, sticky='e', padx=6, pady=5)
        self.custom_run_name = tk.StringVar()
        ttk.Entry(io_frame, textvariable=self.custom_run_name).grid(
            row=6, column=1, sticky='ew', padx=6, pady=5)
        ttk.Label(io_frame,
                  text="Optional — if left empty, the pipeline uses its default naming convention.",
                  style="Muted.TLabel").grid(row=7, column=1, sticky='w', padx=6, pady=(0, 6))

        ttk.Button(io_frame, text="Clear Fields",
                   command=self.clear_pipeline_fields).grid(row=8, column=1, pady=(8, 0), sticky='w', padx=6)

        # -- Run buttons (prominent, colored) ----
        run_btn_frame = tk.Frame(right_col, bg=Theme.CARD)
        run_btn_frame.pack(fill='x', pady=(2, 8))

        self.btn_run_only = ttk.Button(run_btn_frame, text="▶  RUN PIPELINE ONLY",
                                       style="Primary.TButton",
                                       command=lambda: self.start_thread(self.run_pipeline_wrapper))
        self.btn_run_only.pack(fill='x', pady=(0, 6))

        self.btn_run_auto = ttk.Button(run_btn_frame, text="⚡  RUN PIPELINE + POST-PROCESSING (AUTO)",
                                       style="Accent.TButton",
                                       command=lambda: self.start_thread(self.run_automated_cycle))
        self.btn_run_auto.pack(fill='x', pady=(0, 6))

        self.btn_stop = ttk.Button(run_btn_frame, text="■  STOP RUN",
                                   style="Danger.TButton",
                                   command=self.stop_pipeline, state='disabled')
        self.btn_stop.pack(fill='x')

        # -- Progress ----
        self.progress_frame = ttk.LabelFrame(right_col, text="  Progress  ",
                                             style="Card.TLabelframe")
        self.progress_frame.pack(fill='x', pady=(2, 0))

        # Status text on the left, live percentage on the right.
        prog_top = tk.Frame(self.progress_frame, bg=Theme.CARD)
        prog_top.pack(fill='x', padx=4, pady=(2, 6))
        self.progress_var = tk.StringVar(value="Idle")
        ttk.Label(prog_top, textvariable=self.progress_var,
                  style="Bold.TLabel").pack(side='left')
        self.progress_pct = tk.StringVar(value="")
        ttk.Label(prog_top, textvariable=self.progress_pct,
                  style="Pct.TLabel").pack(side='right')

        self.progress_bar = ttk.Progressbar(self.progress_frame, orient='horizontal',
                                            mode='determinate', length=400,
                                            style="Brand.Horizontal.TProgressbar")
        self.progress_bar.pack(fill='x', padx=4, pady=(0, 10))

    def clear_pipeline_fields(self):
        self.input_folder.set("")
        self.output_folder.set("")
        self.custom_run_name.set("")
        self.log("Pipeline input fields cleared.")

    def browse_script(self):
        if sys.platform == "darwin":
            path = self._macos_choose_file("Select Pipeline Script", [("Shell Script", "*.sh")])
            if path:
                self.script_path.set(path)
                self.refresh_config_ui()
                self.log(f"Loaded parameters from: {os.path.basename(path)}")
            return

        self._dialog_open = True
        self.root.update()
        try:
            path = filedialog.askopenfilename(
                filetypes=[("Shell Script", "*.sh")]
            )
        except Exception:
            path = None
        finally:
            self._dialog_open = False
        if path:
            self.script_path.set(path)
            self.refresh_config_ui()
            self.log(f"Loaded parameters from: {os.path.basename(path)}")

    def default_adapter_for(self, script_path):
        """Illumina reads carry only Illumina adapters; ONT libraries carry the
        Nanopore chemistry as well, so each pipeline gets its own list."""
        name = os.path.basename(script_path or "")
        if "MARK-I" in name:
            return self.get_def_path("MARK_Adapter_List_Illumina.txt")
        return self.get_def_path("MARK_Adapter_List_ONT.txt")

    def sync_adapter_to_script(self):
        """Follow the pipeline unless the user has chosen a list of their own."""
        known = {self.get_def_path("MARK_Adapter_List_Illumina.txt"),
                 self.get_def_path("MARK_Adapter_List_ONT.txt")}
        current = self.adapter_path.get().strip()
        if current and current not in known:
            return
        want = self.default_adapter_for(self.script_path.get())
        if current != want:
            self.adapter_path.set(want)
            self.log(f"Adapter list set to {os.path.basename(want)} for {os.path.basename(self.script_path.get())}")

    def refresh_config_ui(self):
        for widget in self.grid_frame.winfo_children():
            widget.destroy()

        self.sync_adapter_to_script()
        script_defaults = self.parse_script_defaults(self.script_path.get())

        headers = ["Parameter", "Script Default", "Your Manual Value", "Override?", "Final Value to Pass"]
        for col, text in enumerate(headers):
            tk.Label(self.grid_frame, text=text,
                     font=(Theme.UI, 9, "bold"),
                     bg=Theme.CARD, fg=Theme.NAVY).grid(row=0, column=col, padx=10, pady=(4, 8), sticky='w')

        # subtle divider
        sep = tk.Frame(self.grid_frame, bg=Theme.BORDER, height=1)
        sep.grid(row=1, column=0, columnspan=5, sticky='ew', pady=(0, 6))

        row = 2
        for var, dash_def in self.dash_defaults.items():
            script_val = script_defaults.get(var, "Not Found")
            is_hardcoded = "(Hardcoded)" in script_val
            clean_script_val = script_val.replace(" (Hardcoded)", "")

            # zebra striping for readability
            row_bg = Theme.CARD if (row % 2 == 0) else Theme.CARD_ALT

            # parameter name
            name_cell = tk.Frame(self.grid_frame, bg=row_bg)
            name_cell.grid(row=row, column=0, sticky='ew', padx=6, pady=2)
            tk.Label(name_cell, text=f"{var}", font=(Theme.UI, 9, "bold"),
                     bg=row_bg, fg=Theme.TEXT).pack(side='left', ipady=3)
            if var in PARAM_HELP:
                q = tk.Label(name_cell, text=" ? ", font=(Theme.UI, 8, "bold"), bg=Theme.TEAL, fg="white",
                             cursor="hand2", padx=1, pady=0)
                q.pack(side='left', padx=(6, 0))
                q.bind("<Button-1>", lambda e, v=var, w=q: self.show_param_help(v, w))

            color = Theme.DISABLED if is_hardcoded else (Theme.SCRIPT_DEF if clean_script_val != "Not Found" else Theme.DISABLED)
            tk.Label(self.grid_frame, text=script_val,
                     foreground=color, font=(Theme.UI, 9, "bold"),
                     bg=row_bg).grid(row=row, column=1, padx=6, sticky='ew', ipady=3)

            if var in self.choice_params:   # a fixed set of values: a drop-down, so it cannot be mistyped
                entry = ttk.Combobox(self.grid_frame, textvariable=self.var_states[var]['entry_var'],
                                     values=self.choice_params[var], width=10, state='readonly')
            else:
                entry = ttk.Entry(self.grid_frame,
                                  textvariable=self.var_states[var]['entry_var'], width=12)
            entry.grid(row=row, column=2, padx=6, sticky='w', pady=2)
            self.var_states[var]['entry_widget'] = entry
            self.var_states[var]['entry_var'].trace_add("write", lambda *args: self.update_inline_summary())

            chk = ttk.Checkbutton(self.grid_frame, variable=self.var_states[var]['override_var'],
                                  command=lambda v=var: [self.toggle_entry_state(v), self.update_inline_summary()])
            chk.grid(row=row, column=3, padx=6, sticky='w')
            self.var_states[var]['chk_widget'] = chk

            final_lbl = tk.Label(self.grid_frame, text="",
                                 font=(Theme.MONO, 10, "bold"),
                                 bg=row_bg)
            final_lbl.grid(row=row, column=4, padx=14, sticky='ew', ipady=3)
            self.var_states[var]['final_label'] = final_lbl

            # fill row background gaps
            self.grid_frame.grid_columnconfigure(0, weight=0)
            self.grid_frame.grid_columnconfigure(4, weight=1)

            if clean_script_val == "Not Found" or is_hardcoded:
                self.var_states[var]['override_var'].set(False)
                chk.config(state='disabled')
                entry.config(state='disabled')
            else:
                self.toggle_entry_state(var)

            row += 1

        self.update_inline_summary()

        # Re-apply scroll bindtags to the newly-built parameter grid widgets so
        # trackpad/wheel scrolling works when the cursor is over them.
        if hasattr(self, "_pipeline_scroll_inner") and hasattr(
            self._pipeline_scroll_inner, "refresh_scroll_bindings"
        ):
            self._pipeline_scroll_inner.refresh_scroll_bindings()

    def update_inline_summary(self):
        script_defaults = self.parse_script_defaults(self.script_path.get())
        for var, state in self.var_states.items():
            s_val_raw = script_defaults.get(var, "Not Found")
            clean_s_val = s_val_raw.replace(" (Hardcoded)", "")
            val = state['entry_var'].get()

            if clean_s_val == "Not Found":
                state['final_label'].config(text="Disabled (Not found in script)", foreground=Theme.DISABLED)
            elif state['override_var'].get():
                state['final_label'].config(text=f"➜ {val}  (Custom Override)", foreground=Theme.OVERRIDE)
            else:
                state['final_label'].config(text=f"➜ {clean_s_val}  (Script Default)", foreground=Theme.SCRIPT_DEF)

    def show_param_help(self, var, anchor):
        """A small card beside the "?" explaining one parameter. Closes on Escape, the button, or a click away."""
        if getattr(self, "_help_win", None) is not None and self._help_win.winfo_exists():
            self._help_win.destroy()
        used, text = PARAM_HELP[var]
        script_val = self.parse_script_defaults(self.script_path.get()).get(var, "not used by this script")
        win = tk.Toplevel(self.root)
        self._help_win = win
        win.title(var)
        win.configure(bg=Theme.BORDER)
        win.resizable(False, False)
        win.transient(self.root)
        card = tk.Frame(win, bg=Theme.CARD, padx=16, pady=12)
        card.pack(fill='both', expand=True, padx=1, pady=1)
        tk.Label(card, text=var, font=(Theme.MONO, 11, "bold"), bg=Theme.CARD, fg=Theme.NAVY,
                 anchor='w').pack(fill='x')
        tk.Label(card, text=f"Used by: {used}   ·   default for {os.path.basename(self.script_path.get())}: {script_val}",
                 font=(Theme.UI, 9), bg=Theme.CARD, fg=Theme.TEXT_MUTED, anchor='w',
                 justify='left', wraplength=420).pack(fill='x', pady=(2, 8))
        tk.Label(card, text=text, font=(Theme.UI, 10), bg=Theme.CARD, fg=Theme.TEXT, anchor='w',
                 justify='left', wraplength=420).pack(fill='x')
        ttk.Button(card, text="Close", command=win.destroy).pack(anchor='e', pady=(12, 0))
        win.bind("<Escape>", lambda e: win.destroy())
        win.bind("<FocusOut>", lambda e: win.after(150, lambda: win.winfo_exists() and win.focus_get() is None and win.destroy()))
        win.update_idletasks()
        x = anchor.winfo_rootx() + anchor.winfo_width() + 8
        y = anchor.winfo_rooty() - 8
        sw, sh = win.winfo_screenwidth(), win.winfo_screenheight()
        x = min(x, sw - win.winfo_width() - 10); y = min(y, sh - win.winfo_height() - 40)
        win.geometry(f"+{x}+{y}")
        win.focus_set()

    def toggle_entry_state(self, var):
        state = self.var_states[var]
        if state['override_var'].get():
            on = 'readonly' if isinstance(state['entry_widget'], ttk.Combobox) else 'normal'
            state['entry_widget'].config(state=on)
        else:
            state['entry_widget'].config(state='disabled')

    def set_all_script_defaults(self):
        for var, state in self.var_states.items():
            if str(state['chk_widget']['state']) != 'disabled':
                state['override_var'].set(False)
                self.toggle_entry_state(var)
        self.update_inline_summary()

    # =========================================================================
    # TAB 2: POST-PROCESSING
    # =========================================================================
    def init_postproc_tab(self):
        scroll_inner = self._make_scrollable_tab(self.tab_post)
        outer = tk.Frame(scroll_inner, bg=Theme.CARD)
        outer.pack(fill='both', expand=True, padx=14, pady=14)

        intro = tk.Label(outer,
                         text="Run any individual step, or use AUTO from Step 1 to run the full chain.",
                         bg=Theme.CARD, fg=Theme.TEXT_MUTED,
                         font=(Theme.UI, 9, "italic"))
        intro.pack(anchor='w', pady=(0, 8))

        # 1. Organize Raw Output
        frame_raw = ttk.LabelFrame(outer, text="  1. Organize Raw Output  ",
                                   style="Card.TLabelframe")
        frame_raw.pack(fill='x', pady=(0, 8))
        frame_raw.columnconfigure(1, weight=1)

        ttk.Label(frame_raw, text="Run Folder:", style="FieldLabel.TLabel").grid(
            row=0, column=0, sticky='e', padx=6, pady=6)
        self.raw_main_dir = tk.StringVar()
        ttk.Entry(frame_raw, textvariable=self.raw_main_dir).grid(
            row=0, column=1, sticky='ew', padx=6, pady=6)
        ttk.Button(frame_raw, text="Browse",
                   command=lambda: self.browse_folder(self.raw_main_dir)).grid(row=0, column=2, padx=6)
        ttk.Button(frame_raw, text="Run Step 1", style="Step.TButton",
                   command=lambda: self.start_thread(self.collect_raw_wrapper)).grid(
            row=0, column=3, padx=(10, 6))

        # 2. Linear VCF Correction
        frame_vcf = ttk.LabelFrame(outer, text="  2. Linear VCF Correction  ",
                                   style="Card.TLabelframe")
        frame_vcf.pack(fill='x', pady=(0, 8))
        frame_vcf.columnconfigure(1, weight=1)

        self.vcf_mod_ref = tk.StringVar(value=self.get_def_path("linearized_mtdna.fasta"))
        self.vcf_orig_ref = tk.StringVar(value=self.get_def_path("rCRS.fasta"))
        self.vcf_target_dir = tk.StringVar()

        ttk.Label(frame_vcf, text="Linearized Ref:", style="FieldLabel.TLabel").grid(
            row=0, column=0, sticky='e', padx=6, pady=4)
        ttk.Entry(frame_vcf, textvariable=self.vcf_mod_ref).grid(row=0, column=1, sticky='ew', padx=6)
        ttk.Button(frame_vcf, text="Browse",
                   command=lambda: self.browse_file(self.vcf_mod_ref, [("FASTA", "*.fasta *.fa")])).grid(
            row=0, column=2, padx=6)

        ttk.Label(frame_vcf, text="Original Circular Ref:", style="FieldLabel.TLabel").grid(
            row=1, column=0, sticky='e', padx=6, pady=4)
        ttk.Entry(frame_vcf, textvariable=self.vcf_orig_ref).grid(row=1, column=1, sticky='ew', padx=6)
        ttk.Button(frame_vcf, text="Browse",
                   command=lambda: self.browse_file(self.vcf_orig_ref, [("FASTA", "*.fasta *.fa")])).grid(
            row=1, column=2, padx=6)

        ttk.Label(frame_vcf, text="VCF Folder:", style="FieldLabel.TLabel").grid(
            row=2, column=0, sticky='e', padx=6, pady=4)
        ttk.Entry(frame_vcf, textvariable=self.vcf_target_dir).grid(row=2, column=1, sticky='ew', padx=6)
        ttk.Button(frame_vcf, text="Browse",
                   command=lambda: self.browse_folder(self.vcf_target_dir)).grid(row=2, column=2, padx=6)

        ttk.Button(frame_vcf, text="Run Step 2", style="Step.TButton",
                   command=lambda: self.start_thread(self.vcf_correct_wrapper)).grid(
            row=3, column=1, pady=(8, 2))

        # 3. BAM Header Cleaning
        frame_bam = ttk.LabelFrame(outer, text="  3. BAM Header Cleaning  ",
                                   style="Card.TLabelframe")
        frame_bam.pack(fill='x', pady=(0, 8))
        frame_bam.columnconfigure(1, weight=1)

        self.bam_target_dir = tk.StringVar()
        ttk.Label(frame_bam, text="BAM Folder:", style="FieldLabel.TLabel").grid(
            row=0, column=0, sticky='e', padx=6, pady=6)
        ttk.Entry(frame_bam, textvariable=self.bam_target_dir).grid(
            row=0, column=1, sticky='ew', padx=6, pady=6)
        ttk.Button(frame_bam, text="Browse",
                   command=lambda: self.browse_folder(self.bam_target_dir)).grid(row=0, column=2, padx=6)
        ttk.Button(frame_bam, text="Run Step 3", style="Step.TButton",
                   command=lambda: self.start_thread(self.bam_clean_wrapper)).grid(
            row=0, column=3, padx=(10, 6))

        # 4. Final Collection
        frame_final = ttk.LabelFrame(outer, text="  4. Final Collection  ",
                                     style="Card.TLabelframe")
        frame_final.pack(fill='x', pady=(0, 8))
        frame_final.columnconfigure(1, weight=1)

        self.final_main_dir = tk.StringVar()
        ttk.Label(frame_final, text="Output Parent Folder:", style="FieldLabel.TLabel").grid(
            row=0, column=0, sticky='e', padx=6, pady=6)
        ttk.Entry(frame_final, textvariable=self.final_main_dir).grid(
            row=0, column=1, sticky='ew', padx=6, pady=6)
        ttk.Button(frame_final, text="Browse",
                   command=lambda: self.browse_folder(self.final_main_dir)).grid(row=0, column=2, padx=6)
        ttk.Button(frame_final, text="Run Step 4", style="Step.TButton",
                   command=lambda: self.start_thread(self.collect_final_wrapper)).grid(
            row=0, column=3, padx=(10, 6))

        # Clear All Button
        ttk.Button(outer, text="Clear All Fields",
                   command=self.clear_postproc_fields).pack(pady=(8, 0))

    def clear_postproc_fields(self):
        self.raw_main_dir.set("")
        self.vcf_target_dir.set("")
        self.bam_target_dir.set("")
        self.final_main_dir.set("")
        self.log("Post-processing directory fields cleared.")

    # =========================================================================
    # PIPELINE EXECUTION ENGINE
    # =========================================================================
    def stop_pipeline(self):
        self.stop_requested = True
        self.log("\n>>> STOP REQUESTED. Terminating processes... <<<")
        self.update_progress_ui(0, 0, custom_text="Stopping...")

        if self.current_process:
            try:
                os.killpg(os.getpgid(self.current_process.pid), signal.SIGTERM)
            except Exception as e:
                self.log(f"Error terminating process: {e}")

    def _handle_stop(self):
        self.update_progress_ui(1, 1, custom_text="Run Stopped.")
        self.safe_show_info("Stopped", "The process was stopped by the user.")

    def run_pipeline_wrapper(self):
        script_defaults = self.parse_script_defaults(self.script_path.get())
        overrides = []
        for v, s in self.var_states.items():
            if s['override_var'].get() and script_defaults.get(v, "Not Found").replace(" (Hardcoded)",
                                                                                       "") != "Not Found":
                overrides.append(v)

        if overrides:
            msg = "Manual Overrides Active:\n"
            for o in overrides:
                msg += f" • {o} = {self.var_states[o]['entry_var'].get()}\n"
            msg += "\nProceed with these custom settings?"
            if not messagebox.askyesno("Confirm Settings", msg):
                return

        success, wd = self._execute_pipeline()

        if self.stop_requested:
            return self._handle_stop()

        if success:
            self.update_progress_ui(1, 1, custom_text="Pipeline Execution Complete!")
            self._finish_message(wd, "Success", f"Pipeline Complete.\nFolder: {wd}")
            self.raw_main_dir.set(wd)
            self.final_main_dir.set(wd)
        elif wd and os.path.exists(wd):
            self.update_progress_ui(1, 1, custom_text="Pipeline Partially Failed.")
            self._show_failure("Pipeline Failed", wd)
        else:
            self.update_progress_ui(1, 1, custom_text="Pipeline Failed.")
            self._show_failure("Pipeline Failed", None)

    @staticmethod
    def _find_run_output(exec_dir, launched_at, run_name=""):
        """Locate the folder a run produced, when the pipeline did not report it.

        Prefers an exact match on the custom run name, then the newest folder in
        exec_dir created since the run started.
        """
        def from_this_run(path):
            try:
                return os.path.isdir(path) and os.path.getmtime(path) >= launched_at - 5
            except OSError:
                return False

        if run_name:
            direct = os.path.join(exec_dir, run_name)
            if from_this_run(direct):
                return direct
        try:
            candidates = []
            for name in os.listdir(exec_dir):
                path = os.path.join(exec_dir, name)
                if from_this_run(path):
                    candidates.append((os.path.getmtime(path), path))
            if candidates:
                return max(candidates)[1]
        except OSError:
            pass
        return None

    def _show_failure(self, title, folder):
        """v1.7.5: say why a run failed, in the pipeline's own words, instead of only that it did."""
        reason = self.last_error or "The pipeline stopped before it finished. See the activity log."
        self.safe_show_error(title, reason + (f"\n\nRun folder: {folder}" if folder and os.path.exists(folder) else ""))

    def _execute_pipeline(self):
        self.last_error = ""
        script = self.script_path.get()
        inp = self.input_folder.get()
        out_base = self.output_folder.get().strip()

        if not os.path.exists(script) or not os.path.exists(inp):
            self.last_error = "The pipeline script or the input folder was not found."
            self.log("Error: Script or Input Folder missing.")
            return False, None

        total_files = self.count_input_files(inp)
        files_done_count = 0
        self.log(f"Detected {total_files} input samples in {inp}")
        self.update_progress_ui(0, total_files, "Starting")

        env = os.environ.copy()
        for var, state in self.var_states.items():
            if state['override_var'].get():
                env[var] = state['entry_var'].get()

        # freebayes is located, not set: from FREEBAYES in the environment, PATH or a conda env named mark_fb
        if not env.get('FREEBAYES'):
            fb = self.find_freebayes()
            if fb:
                env['FREEBAYES'] = fb
                self.log(f"Variant caller: freebayes at {fb}")
            else:
                self.log("Warning: freebayes not found on PATH or in a conda environment named mark_fb. Install it with: "
                         "conda create -n mark_fb -c conda-forge -c bioconda freebayes=1.3.10")
        else:
            self.log(f"Variant caller: freebayes at {env['FREEBAYES']} (FREEBAYES set in the environment)")
        env['ref'] = self.ref_path.get()
        env['regions_bed'] = self.bed_path.get()
        if self.adapter_path.get():
            env['ADAPTER_FILE'] = self.adapter_path.get()

        run_name = self.custom_run_name.get().strip()
        if run_name:
            env['RUN_NAME'] = run_name

        # normpath strips the trailing separator the macOS folder chooser appends;
        # without it os.path.dirname returns the input folder itself and the run
        # lands inside the input rather than beside it.
        if out_base:
            exec_dir = os.path.abspath(os.path.normpath(out_base))
        else:
            exec_dir = os.path.dirname(os.path.abspath(os.path.normpath(inp)))

        # Tell the pipeline where to create the run folder rather than relying on
        # the working directory, so the GUI and a direct CLI call agree.
        env['OUTPUT_DIR'] = exec_dir

        # The output base directory is also the pipeline's working directory.
        # Create it if the user typed a path that does not exist yet, and fail
        # loudly rather than letting Popen raise a bare "No such file or directory".
        try:
            os.makedirs(exec_dir, exist_ok=True)
        except OSError as e:
            self.log(f"Error: cannot use output base directory '{exec_dir}': {e}")
            self.safe_show_error("Output Folder",
                                 f"Cannot create or write to the output base directory:\n\n{exec_dir}\n\n{e}")
            return False, None

        self.log(f"Output base directory: {exec_dir}")
        if run_name:
            self.log(f"Custom run name: {os.path.join(exec_dir, run_name)}")

        captured_dir = None
        launched_at = datetime.now().timestamp()

        try:
            self.log(f"--- Launching bash {os.path.basename(script)} ---")
            self.current_process = subprocess.Popen(["bash", script, inp], cwd=exec_dir, env=env,
                                                    stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                                    universal_newlines=True,
                                                    preexec_fn=os.setsid)

            for line in self.current_process.stdout:
                line_clean = line.strip()
                self.log(line_clean)
                if line_clean.startswith("Error:"):
                    self.last_error = line_clean[len("Error:"):].strip()
                    self.last_error = self.last_error[:1].upper() + self.last_error[1:]

                if line_clean.startswith("Processing "):
                    sample_name = line_clean.replace("Processing sample: ", "").replace("Processing ", "").strip()
                    display_count = min(files_done_count + 1, total_files)
                    self.update_progress_ui(files_done_count, total_files,
                                            custom_text=f"Working on {display_count}/{total_files}: {sample_name}...")

                if line_clean.startswith("Completed: ") or line_clean.startswith("Completed ") or line_clean.startswith("Completed Diagnostic Split: "):
                    files_done_count += 1
                    display_count = min(files_done_count, total_files)
                    self.update_progress_ui(display_count, total_files, "Processing")

                if "All outputs written to:" in line_clean:
                    captured_dir = os.path.join(exec_dir, line_clean.split("written to:")[1].strip())

            self.current_process.wait()

            if self.stop_requested:
                self.log("--- PIPELINE ABORTED BY USER ---")
                return False, None

            # The pipeline announces its folder on stdout. If that line never
            # arrived (an early failure, for instance), fall back to the newest
            # output folder this run created so the user is still told where to look.
            if not captured_dir:
                captured_dir = self._find_run_output(exec_dir, launched_at, run_name)
                if captured_dir:
                    self.log(f"Output folder located by scan: {captured_dir}")

            # v1.7.5: a run that completed no library is never reported as a success
            ok = self.current_process.returncode == 0 and files_done_count > 0
            if ok:
                self.last_error = ""
                self.update_progress_ui(total_files, total_files, "Finished")
            elif not self.last_error and files_done_count == 0:
                self.last_error = "No library was processed. See the activity log."
            return ok, captured_dir

        except Exception as e:
            if not self.stop_requested:
                self.log(f"Execution Error: {e}")
                self.update_progress_ui(0, 0, custom_text="Execution Error!")
            return False, None
        finally:
            self.current_process = None

    # =========================================================================
    # CORE POST-PROCESSING LOGIC
    # =========================================================================
    def _run_raw_collection(self, root):
        if not root or not os.path.exists(root): return False
        vcf_dir = os.path.join(root, "vcfs")
        bam_dir = os.path.join(root, "sorted_bams")
        os.makedirs(vcf_dir, exist_ok=True)
        os.makedirs(bam_dir, exist_ok=True)

        self.log(f"--- ORGANIZING FILES INSIDE: {os.path.basename(root)} ---")
        count = 0

        for r, d, f in os.walk(root):
            if self.stop_requested: return False
            if os.path.abspath(r) == os.path.abspath(vcf_dir) or \
                    os.path.abspath(r) == os.path.abspath(bam_dir) or \
                    "Final_Pipeline_Results" in r:
                continue

            for file in f:
                src = os.path.join(r, file)
                if file.lower().endswith(('.vcf', '.vcf.gz')):
                    self.copy_with_suffix(src, vcf_dir)
                    count += 1
                elif file.endswith(('sorted.bam', 'sorted.bam.bai', 'sorted.bai')):
                    self.copy_with_suffix(src, bam_dir)
                    count += 1

        self.log(f"Step 1: Raw files organized. Copied {count} files.")
        return True

    def _run_vcf_correction(self, folder, orig_ref):
        """Convert each VCF from the linearised reference to the original (rCRS) coordinates: POS through the
        position map, CHROM and ##contig to the original reference's name and length, ##reference to the
        original reference, and the records sorted by the new POS."""
        if not folder or not os.path.exists(orig_ref): return False
        self.log("--- STARTING VCF CORRECTION ---")

        try:
            pos_map = self.create_position_map(orig_ref, split_pos=8284)
            rec = next(SeqIO.parse(orig_ref, "fasta"))
            chrom, chrom_len = rec.id, len(rec.seq)
            files = [f for f in os.listdir(folder) if f.lower().endswith('.vcf') and "corrected" not in f]
            count = 0

            for f in files:
                if self.stop_requested: return False
                input_path = os.path.join(folder, f)
                output_path = os.path.join(folder, f.replace(".vcf", "_corrected.vcf"))
                header, records = [], []
                with open(input_path, "r") as fin:
                    for line in fin:
                        if line.startswith("##contig="):
                            header.append(f"##contig=<ID={chrom},length={chrom_len}>\n")
                        elif line.startswith("##reference="):
                            header.append(f"##reference=file://{os.path.abspath(orig_ref)}\n")
                        elif line.startswith("#"):
                            header.append(line)
                        else:
                            parts = line.rstrip("\n").split("\t")
                            if len(parts) > 1 and parts[1].isdigit():
                                parts[1] = str(pos_map.get(int(parts[1]), int(parts[1])))
                                parts[0] = chrom
                            records.append(parts)
                records.sort(key=lambda p: int(p[1]) if len(p) > 1 and p[1].isdigit() else 0)
                with open(output_path, "w") as fout:
                    fout.writelines(header)
                    fout.writelines("\t".join(p) + "\n" for p in records)
                count += 1

            self.log(f"Step 2: VCF positions corrected for {count} files (contig {chrom}, sorted by position).")
            return True
        except Exception as e:
            self.log(f"Error during VCF correction: {e}")
            return False

    def _run_bam_cleaning(self, folder):
        if not folder or not os.path.exists(folder): return False
        self.log("--- STARTING BAM CLEANING ---")

        bam_files = [f for f in os.listdir(folder) if f.endswith(".bam") and "cleaned" not in f]
        count = 0

        for f in bam_files:
            if self.stop_requested: return False
            input_path = os.path.join(folder, f)
            output_path = os.path.join(folder, f.replace(".bam", "_cleaned.bam"))

            try:
                header_sam = os.path.join(folder, "temp_header.sam")
                with open(header_sam, "w") as h:
                    subprocess.run(["samtools", "view", "-H", input_path], stdout=h, check=True)

                new_header = os.path.join(folder, "new_header.sam")
                with open(header_sam, "r") as fin, open(new_header, "w") as fout:
                    subprocess.run(["sed", "-E", "/^@PG.*ID:samtools/d"], stdin=fin,
                                   stdout=fout, check=True)

                with open(output_path, "wb") as out_bam:
                    subprocess.run(["samtools", "reheader", new_header, input_path], stdout=out_bam, check=True)

                subprocess.run(["samtools", "index", output_path], check=True)

                if os.path.exists(header_sam): os.remove(header_sam)
                if os.path.exists(new_header): os.remove(new_header)
                count += 1
            except Exception as e:
                self.log(f"Error processing {f}: {e}")

        self.log(f"Step 3: BAM headers cleaned for {count} files.")
        return True

    FINAL_README = """MARK final results - {run}

The result of this run:
  corrected_vcfs/   the calls. One pair per library:
                      <library>_trimmed_clean_corrected.vcf  SNVs called, outside homopolymer regions and excluded sites
                      <library>_trimmed_snps_corrected.vcf   SNVs called, homopolymer sites included
                    With VARIANT_CALLER=both, also (freebayes still makes the calls above):
                      <library>_trimmed_bcftools_clean/snps_corrected.vcf  the same two call sets from bcftools
                      <library>_trimmed_snps_both_callers_corrected.vcf    every SNV in either snps set, tagged
                                                     CALLERS=both / freebayes_only / bcftools_only
                    <library>_trimmed_heteroplasmy_corrected.vcf  heteroplasmy report (v1.6): every allele at
                                                     HET_MIN_AF (5%) or more, fraction in INFO/HET_AF; for review
                    Positions are rCRS ({chrom}), sorted.
  cleaned_bams/     the final BAM of each library (<library>_trimmed_sorted_cleaned.bam), primer bases
                    clipped (hard clips by default): the reads the calls were made from. Aligned to the LINEARISED reference:
                    open them in IGV with reference/{ref_name}.
  sample_reports/   <library>_final_sample_report.tsv: the calls with heteroplasmy and depth, then review
                    sections (length variants, homopolymer sites, sites below the call threshold, and
                    heteroplasmy: every allele at HET_MIN_AF or more; mixture check: is there a second haplotype?).
                    With VARIANT_CALLER=both: <library>_caller_comparison.txt, what each caller called.
                    <library>_mixture_check.tsv (v1.7): the mixture check, a second haplotype (minor bases
                    linked on the same reads) and its estimated share; a library with one is in WARNINGS.txt.
  qc/               <library>_amplicon_depth.tsv (depth per amplicon) and, where made,
                    <library>_aligned_filter_by_amplicon.tsv (fragments removed after alignment).
  run_summary.txt   the settings and the reads kept at every step, per library.
  WARNINGS.txt      {warnings}

For review, not results:
  review/corrected_vcfs/   every other VCF: calls from the unclipped review BAM (baseline_*), the unfiltered
                           (raw) and intermediate call sets, homopolymer sites.
  review/cleaned_bams/     the review ("baseline") BAM: the same reads without primer clipping.
The alignment intermediates (initial, pe, se BAMs) and the intermediate FASTQs stay in the run folder.
"""

    def _run_final_collection(self, root):
        if not root or not os.path.exists(root): return False

        final_dir = os.path.join(root, "Final_Pipeline_Results")
        out = {k: os.path.join(final_dir, *v) for k, v in {
            "vcf": ("corrected_vcfs",), "bam": ("cleaned_bams",), "reports": ("sample_reports",), "qc": ("qc",),
            "ref": ("reference",), "review_vcf": ("review", "corrected_vcfs"), "review_bam": ("review", "cleaned_bams")}.items()}
        for d in out.values():
            os.makedirs(d, exist_ok=True)

        self.log(f"--- FINAL COLLECTION -> {os.path.basename(final_dir)} ---")

        src_vcf = os.path.join(root, "vcfs")
        src_bam = os.path.join(root, "sorted_bams")
        count = 0

        if os.path.exists(src_vcf):
            for f in sorted(os.listdir(src_vcf)):
                if self.stop_requested: return False
                if "corrected" in f and f.endswith(('.vcf', '.vcf.gz')):
                    is_call = f.endswith(("_trimmed_clean_corrected.vcf", "_trimmed_snps_corrected.vcf",
                                          "_trimmed_bcftools_clean_corrected.vcf", "_trimmed_bcftools_snps_corrected.vcf",
                                          "_trimmed_snps_both_callers_corrected.vcf",
                                          "_trimmed_heteroplasmy_corrected.vcf"))
                    self.copy_with_suffix(os.path.join(src_vcf, f), out["vcf"] if is_call else out["review_vcf"])
                    count += 1

        if os.path.exists(src_bam):
            for f in sorted(os.listdir(src_bam)):
                if self.stop_requested: return False
                if "cleaned" in f and f.endswith(('.bam', '.bai', '.bam.bai')):
                    if "_trimmed_sorted_cleaned." in f:
                        dest = out["bam"]
                    elif "_baseline_sorted_cleaned." in f:
                        dest = out["review_bam"]
                    else:
                        continue                  # alignment intermediates stay in sorted_bams/
                    self.copy_with_suffix(os.path.join(src_bam, f), dest)
                    count += 1

        for name in ("WARNINGS.txt", "run_summary.txt"):
            if os.path.isfile(os.path.join(root, name)):
                self.copy_with_suffix(os.path.join(root, name), final_dir)
                count += 1
        skip = {"vcfs", "sorted_bams", "Final_Pipeline_Results", "primer_files"}
        for d in sorted(os.listdir(root)):
            lib_dir = os.path.join(root, d)
            if d in skip or not os.path.isdir(lib_dir):
                continue
            for f in sorted(os.listdir(lib_dir)):
                if f.endswith(("_final_sample_report.tsv", "_caller_comparison.txt", "_mixture_check.tsv")):
                    self.copy_with_suffix(os.path.join(lib_dir, f), out["reports"]); count += 1
                elif f.endswith(("_amplicon_depth.tsv", "_aligned_filter_by_amplicon.tsv")):
                    self.copy_with_suffix(os.path.join(lib_dir, f), out["qc"]); count += 1

        ref = self.ref_path.get()
        for p in (ref, ref + ".fai"):
            if p and os.path.isfile(p) and not os.path.exists(os.path.join(out["ref"], os.path.basename(p))):
                shutil.copy2(p, out["ref"])
        chrom = "rCRS"
        try:
            chrom = next(SeqIO.parse(self.vcf_orig_ref.get(), "fasta")).id
        except Exception:
            pass
        warns = self._run_warnings(root)
        with open(os.path.join(final_dir, "README.txt"), "w") as fh:
            fh.write(self.FINAL_README.format(
                run=os.path.basename(os.path.normpath(root)), chrom=chrom, ref_name=os.path.basename(ref or "linearized_mtdna.fasta"),
                warnings=(f"{len(warns)} warning(s) for this run - read this first." if warns
                          else "not present: this run had no warnings.")))

        self.log(f"Step 4: Final results gathered. Copied {count} files.")
        return True

    # =========================================================================
    # UI WRAPPERS FOR POST-PROCESSING BUTTONS
    # =========================================================================
    def collect_raw_wrapper(self):
        self.update_progress_ui(0, 0, custom_text="Organizing Raw Files...")
        if self._run_raw_collection(self.raw_main_dir.get()):
            self.update_progress_ui(1, 1, custom_text="Raw Files Organized!")
            self.safe_show_info("Done", "Raw files collected.")
        elif self.stop_requested:
            self._handle_stop()

    def vcf_correct_wrapper(self):
        self.update_progress_ui(0, 0, custom_text="Correcting VCFs...")
        if self._run_vcf_correction(self.vcf_target_dir.get(), self.vcf_orig_ref.get()):
            self.update_progress_ui(1, 1, custom_text="VCF Correction Complete!")
            self.safe_show_info("Done", "VCF correction complete.")
        elif self.stop_requested:
            self._handle_stop()

    def bam_clean_wrapper(self):
        self.update_progress_ui(0, 0, custom_text="Cleaning BAM Headers...")
        if self._run_bam_cleaning(self.bam_target_dir.get()):
            self.update_progress_ui(1, 1, custom_text="BAM Headers Cleaned!")
            self.safe_show_info("Done", "BAM headers cleaned.")
        elif self.stop_requested:
            self._handle_stop()

    def collect_final_wrapper(self):
        self.update_progress_ui(0, 0, custom_text="Gathering Final Results...")
        if self._run_final_collection(self.final_main_dir.get()):
            self.update_progress_ui(1, 1, custom_text="Final Collection Complete!")
            self.safe_show_info("Done", "Final collection complete. Files moved to Final_Pipeline_Results.")
        elif self.stop_requested:
            self._handle_stop()

    # =========================================================================
    # FULL AUTO CYCLE
    # =========================================================================
    def run_automated_cycle(self):
        self.log("=== AUTO-CYCLE START ===")
        success, folder = self._execute_pipeline()

        if self.stop_requested:
            return self._handle_stop()

        if success and folder:
            self.update_progress_ui(0, 4, custom_text="Post-Processing: Organizing Raw Files (Step 1/4)")
            self.raw_main_dir.set(folder)
            self._run_raw_collection(folder)
            if self.stop_requested: return self._handle_stop()

            self.update_progress_ui(1, 4, custom_text="Post-Processing: Correcting VCFs (Step 2/4)")
            vcf_dir = os.path.join(folder, "vcfs")
            self.vcf_target_dir.set(vcf_dir)
            self._run_vcf_correction(vcf_dir, self.vcf_orig_ref.get())
            if self.stop_requested: return self._handle_stop()

            self.update_progress_ui(2, 4, custom_text="Post-Processing: Cleaning BAMs (Step 3/4)")
            bam_dir = os.path.join(folder, "sorted_bams")
            self.bam_target_dir.set(bam_dir)
            self._run_bam_cleaning(bam_dir)
            if self.stop_requested: return self._handle_stop()

            self.update_progress_ui(3, 4, custom_text="Post-Processing: Gathering Results (Step 4/4)")
            self.final_main_dir.set(folder)
            self._run_final_collection(folder)
            if self.stop_requested: return self._handle_stop()

            self.update_progress_ui(4, 4, custom_text="All Processing Complete!")
            self._finish_message(folder, "Auto Cycle", "Full Pipeline + Post-Processing Finished Successfully!\n"
                                 f"Results: {os.path.join(folder, 'Final_Pipeline_Results')}")
        elif folder:
            self.update_progress_ui(1, 1, custom_text="Auto Cycle Partially Failed.")
            self._show_failure("Auto Cycle Failed", folder)
        else:
            self.update_progress_ui(1, 1, custom_text="Auto Cycle Failed.")
            self._show_failure("Auto Cycle Failed", None)

    # =========================================================================
    # HELPERS
    # =========================================================================
    def copy_with_suffix(self, src, dest_dir):
        base = os.path.basename(src)
        name, ext = os.path.splitext(base)
        candidate = os.path.join(dest_dir, base)
        if os.path.exists(candidate):
            i = 1
            while True:
                new_name = f"{name}_{i}{ext}"
                candidate = os.path.join(dest_dir, new_name)
                if not os.path.exists(candidate):
                    break
                i += 1
        shutil.copy2(src, candidate)
        self.log(f"Copied: {base}")

    def create_position_map(self, fasta, split_pos=8284):
        rec = list(SeqIO.parse(fasta, "fasta"))[0]
        g_len = len(rec.seq)
        mapping = {}
        for i in range(g_len):
            orig = i + 1
            lin = (i + (g_len - split_pos) + 1) if i < split_pos else (i - split_pos + 1)
            mapping[lin] = orig
        return mapping

    def _macos_choose_file(self, title="Select File", filetypes=None):
        extensions = []
        if filetypes:
            for label, ext_str in filetypes:
                for part in ext_str.split():
                    ext = part.replace("*.", "").replace("*", "").strip(".")
                    if ext and ext != "*":
                        extensions.append(ext)
        
        if extensions:
            ext_list = ", ".join(f'"{e}"' for e in extensions)
            as_script = f'POSIX path of (choose file of type {{{ext_list}}} with prompt "{title}")'
        else:
            as_script = f'POSIX path of (choose file with prompt "{title}")'
            
        try:
            res = subprocess.run(["osascript", "-e", as_script], capture_output=True, text=True)
            if res.returncode == 0:
                return res.stdout.strip()
        except Exception:
            pass
        return None

    def _macos_choose_folder(self, title="Select Folder"):
        as_script = f'POSIX path of (choose folder with prompt "{title}")'
        try:
            res = subprocess.run(["osascript", "-e", as_script], capture_output=True, text=True)
            if res.returncode == 0:
                return res.stdout.strip()
        except Exception:
            pass
        return None

    def browse_file(self, var, filetypes=[("All Files", "*.*")]):
        if sys.platform == "darwin":
            p = self._macos_choose_file("Select File", filetypes)
            if p:
                var.set(p)
            return

        self._dialog_open = True
        self.root.update()
        try:
            p = filedialog.askopenfilename(
                filetypes=filetypes
            )
        except Exception:
            p = None
        finally:
            self._dialog_open = False
        if p:
            var.set(p)

    def browse_folder(self, var):
        if sys.platform == "darwin":
            p = self._macos_choose_folder("Select Folder")
            if p:
                var.set(p)
            return

        self._dialog_open = True
        self.root.update()
        try:
            p = filedialog.askdirectory()
        except Exception:
            p = None
        finally:
            self._dialog_open = False
        if p:
            var.set(p)

    def start_thread(self, func):
        def wrapper():
            self.set_ui_state(is_running=True)
            self.stop_requested = False
            try:
                func()
            finally:
                self.set_ui_state(is_running=False)

        threading.Thread(target=wrapper, daemon=True).start()


class _Value:
    """Stands in for a Tk StringVar outside the GUI."""
    def __init__(self, v):
        self.v = v

    def get(self):
        return self.v


class HeadlessPostProcessor:
    """The four Post-Processing steps without a window: MARKLaunch.py --postprocess RUN_FOLDER.
    It runs the dashboard's own step functions, in the order the AUTO button runs them."""
    FINAL_README = MitoPipelineDashboard.FINAL_README
    _run_warnings = staticmethod(MitoPipelineDashboard._run_warnings)
    copy_with_suffix = MitoPipelineDashboard.copy_with_suffix
    create_position_map = MitoPipelineDashboard.create_position_map
    _run_raw_collection = MitoPipelineDashboard._run_raw_collection
    _run_vcf_correction = MitoPipelineDashboard._run_vcf_correction
    _run_bam_cleaning = MitoPipelineDashboard._run_bam_cleaning
    _run_final_collection = MitoPipelineDashboard._run_final_collection

    def __init__(self, linear_ref, circular_ref):
        self.stop_requested = False
        self.ref_path, self.vcf_orig_ref = _Value(linear_ref), _Value(circular_ref)

    def log(self, message):
        print(message, flush=True)

    def run(self, folder):
        # v1.7.5: a folder without library results is an error, not a success
        if not any(name.endswith(".vcf") for sub in os.scandir(folder) if sub.is_dir() for name in os.listdir(sub.path)):
            print(f"Error: no library results (VCF files) were found in '{folder}'.", file=sys.stderr)
            return 1
        steps = [("Organizing raw files", lambda: self._run_raw_collection(folder)),
                 ("Correcting VCFs to rCRS", lambda: self._run_vcf_correction(os.path.join(folder, "vcfs"),
                                                                             self.vcf_orig_ref.get())),
                 ("Cleaning BAM headers", lambda: self._run_bam_cleaning(os.path.join(folder, "sorted_bams"))),
                 ("Gathering final results", lambda: self._run_final_collection(folder))]
        for i, (name, step) in enumerate(steps, 1):
            print(f"=== Post-processing step {i}/4: {name} ===", flush=True)
            if step() is False:
                print(f"Error: step {i} ({name}) failed.", file=sys.stderr)
                return 1
        print(f"Done. Results: {os.path.join(folder, 'Final_Pipeline_Results')}")
        return 0


CLI_HELP = """MARK v1.7.5 launcher

  python3 MARKLaunch.py                          open the dashboard (GUI)
  python3 MARKLaunch.py --postprocess RUN_FOLDER run the four Post-Processing steps on a finished run folder
                                                 (the folder MARK.sh / MARK-I.sh created), without the GUI

Options for --postprocess:
  --linear-ref FASTA    the linearised reference the run used   (default: linearized_mtdna.fasta beside this script)
  --rcrs FASTA          the circular reference to convert to    (default: rCRS.fasta beside this script)
"""


def _cli(argv):
    here = os.path.dirname(os.path.abspath(__file__))
    if argv[0] in ("-h", "--help"):
        print(CLI_HELP)
        return 0
    if argv[0] != "--postprocess" or len(argv) < 2:
        print(CLI_HELP, file=sys.stderr)
        return 2
    folder = os.path.abspath(argv[1])
    opts = dict(zip(argv[2::2], argv[3::2]))
    linear = opts.get("--linear-ref", os.path.join(here, "linearized_mtdna.fasta"))
    circular = opts.get("--rcrs", os.path.join(here, "rCRS.fasta"))
    for label, path in (("run folder", folder), ("--linear-ref", linear), ("--rcrs", circular)):
        if not os.path.exists(path):
            print(f"Error: {label} '{path}' not found.", file=sys.stderr)
            return 1
    return HeadlessPostProcessor(linear, circular).run(folder)


if __name__ == "__main__":
    if len(sys.argv) > 1:
        sys.exit(_cli(sys.argv[1:]))
    root = tk.Tk()
    app = MitoPipelineDashboard(root)
    root.mainloop()
