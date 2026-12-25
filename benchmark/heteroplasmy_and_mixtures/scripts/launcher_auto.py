#!/usr/bin/env python3
"""Run MARK the way a user does from the launcher: open MARKLaunch.py, choose the pipeline script, the
input folder, an output folder and a run name, leave every parameter at its script default, and press
"RUN PIPELINE + POST-PROCESSING (AUTO)". The window is created but kept hidden; the code that runs is the
launcher's own run_automated_cycle (pipeline, then the four post-processing steps). Pop-up messages are
written to stdout instead of shown.

usage: launcher_auto.py <MARK.sh|MARK-I.sh> <input folder> <output folder> <run name>
"""
import os, sys, tkinter as tk

HERE = os.path.dirname(os.path.abspath(__file__))
PIPE = os.environ.get("MARK_PIPE", os.path.dirname(os.path.dirname(os.path.dirname(HERE))))   # the MARK repository
sys.path.insert(0, PIPE)
import MARKLaunch

script, inp, out, name = sys.argv[1:5]
root = tk.Tk()
root.withdraw()
app = MARKLaunch.MitoPipelineDashboard(root)
app.safe_show_info = lambda t, m: print(f"[launcher pop-up] {t}: {m}", flush=True)
app.safe_show_error = lambda t, m: print(f"[launcher pop-up ERROR] {t}: {m}", flush=True)
app.safe_show_warning = lambda t, m: print(f"[launcher pop-up WARNING] {t}: {m}", flush=True)

app.script_path.set(f"{PIPE}/{script}")       # "Browse" for the script, as browse_script does
app.refresh_config_ui()
app.input_folder.set(inp)
app.output_folder.set(out)
app.custom_run_name.set(name)
print(f"script {app.script_path.get()}\nadapters {app.adapter_path.get()}\nreference {app.ref_path.get()}\n"
      f"regions {app.bed_path.get()}\nrCRS for VCF correction {app.vcf_orig_ref.get()}", flush=True)
print("parameters (script defaults, no overrides):",
      {k: v for k, v in app.parse_script_defaults(app.script_path.get()).items()}, flush=True)

app.stop_requested = False
app.run_automated_cycle()
