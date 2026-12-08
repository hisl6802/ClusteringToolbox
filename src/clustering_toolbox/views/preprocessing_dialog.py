import tkinter as tk
from tkinter import ttk

class PreProcessingDialog(tk.Toplevel):
    def __init__(self, parent):
        super().__init__(parent)
        self.title("Clustering options")
        self.resizable(False, False)
        self.transient(parent)      # stays on top of the parent window
        self.result = None          # stays None unless the user clicks OK

        self.n_clusters = tk.IntVar(value=3)
        self.method = tk.StringVar(value="kmeans")

        body = ttk.Frame(self, padding=15)
        body.grid(row=0, column=0)

        ttk.Label(body, text="Number of clusters:").grid(row=0, column=0, sticky="w", pady=4)
        ttk.Spinbox(body, from_=2, to=50, textvariable=self.n_clusters, width=8).grid(
            row=0, column=1, padx=(10, 0))

        ttk.Label(body, text="Method:").grid(row=1, column=0, sticky="w", pady=4)
        ttk.Combobox(body, textvariable=self.method, state="readonly",
                     values=["kmeans", "hierarchical", "dbscan", "Leiden Community Detection"], width=14).grid(
            row=1, column=1, padx=(10, 0))

        buttons = ttk.Frame(body)
        buttons.grid(row=2, column=0, columnspan=2, pady=(15, 0), sticky="e")
        ttk.Button(buttons, text="Cancel", command=self.destroy).grid(row=0, column=0, padx=(0, 8))
        ttk.Button(buttons, text="OK", command=self._ok).grid(row=0, column=1)

        self.bind("<Return>", lambda e: self._ok())
        self.bind("<Escape>", lambda e: self.destroy())

        self.grab_set()             # block clicks on the main window
        self.wait_window(self)      # pause here until this window is destroyed

    def _ok(self):
        try:
            self.result = {
                "n_clusters": self.n_clusters.get(),
                "method": self.method.get(),
            }
        except tk.TclError:         # user typed something that isn't an integer
            return
        self.destroy()