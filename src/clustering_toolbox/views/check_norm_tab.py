import tkinter as tk
from tkinter import ttk
import clustering_toolbox.config as config


class CheckNormTab(ttk.Frame):
    def __init__(self, parent, title, on_close, on_run):
        super().__init__(parent, padding=10)
        self._on_run = on_run                      # store the callback

        self.transform = tk.StringVar(value=config.transformList[0])
        self.scaling = tk.StringVar(value=config.scaleList[0])

        self.columnconfigure(0, weight=1)
        self.rowconfigure(2, weight=1)             # results row stretches

        # row 0: title
        ttk.Label(self, text=title, font=("Helvetica", 14, "bold")).grid(
            row=0, column=0, sticky="w")

        # row 1: options
        body = ttk.Frame(self, padding=(0, 10))
        body.grid(row=1, column=0, sticky="w")

        ttk.Label(body, text="Transformation:").grid(row=0, column=0, sticky="w", pady=4)
        ttk.Combobox(body, textvariable=self.transform, state="readonly",
                     values=config.transformList, width=14).grid(
            row=0, column=1, padx=(10, 0))

        ttk.Label(body, text="Scaling:").grid(row=1, column=0, sticky="w", pady=4)
        ttk.Combobox(body, textvariable=self.scaling, state="readonly",
                     values=config.scaleList, width=14).grid(
            row=1, column=1, padx=(10, 0))

        # row 2: results
        self.output = tk.Text(self, height=10, state="disabled", wrap="word")
        self.output.grid(row=2, column=0, sticky="nsew")

        # row 3: buttons
        buttons = ttk.Frame(self)
        buttons.grid(row=3, column=0, sticky="e", pady=(10, 0))
        ttk.Button(buttons, text="Close tab", command=on_close).grid(
            row=0, column=0, padx=(0, 8))
        ttk.Button(buttons, text="Run", command=self._run).grid(row=0, column=1)
    
    def get_values(self):
        return {"transform": self.transform.get(), "scaling": self.scaling.get()}

    def _run(self):
        self._on_run(self.get_values())

    def show_results(self, text):
        self.output.configure(state="normal")
        self.output.delete("1.0", "end")
        self.output.insert("end", text)
        self.output.configure(state="disabled")