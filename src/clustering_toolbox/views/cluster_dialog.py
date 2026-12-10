import tkinter as tk
from tkinter import ttk

## import from my builds. 
from clustering_toolbox.views.header import HeaderFrame
from clustering_toolbox.views.button_panel import ButtonPanel

class ClusterDialog(tk.Toplevel):
    def __init__(self, parent,rows):
        super().__init__(parent)
        self.title("Clustering options")
        # self.resizable(False, False)
        self.transient(parent)      # stays on top of the parent window
        self.result = None          # stays None unless the user clicks OK

        ## set up the visuals. 
        self.columnconfigure(0, weight=1)
        self.rowconfigure(1, weight=1)

        self.header = HeaderFrame(
            self, title="Clustering Analyses",
            subtitle="All the clustering approaches")
        self.header.grid(row=0, column=0, sticky="ew")

        self.notebook = ttk.Notebook(self)
        self.notebook.grid(row=1, column=0, sticky="nsew", padx=10, pady=(0, 10))

        # tab 0: action buttons (the notebook places it, so no .grid() here)
        self.buttons = ButtonPanel(self.notebook, rows=rows)
        self.notebook.add(self.buttons, text="Actions")

        self._tabs = {}                 # name -> frame, prevents duplicate tabs

        footer = ttk.Frame(self, padding=(10, 0, 10, 10))
        footer.grid(row=2, column=0, sticky="e")
        ttk.Button(footer, text="Close", command=self.destroy).grid(row=0, column=0)

        self.bind("<Escape>", lambda e: self.destroy())

    def add_tab(self, name, frame_factory):
        """Create the tab if needed, then select it. Returns the tab's frame."""
        frame = self._tabs.get(name)
        if frame is None or not frame.winfo_exists():
            frame = frame_factory(self.notebook)
            self._tabs[name] = frame
            self.notebook.add(frame, text=name)
        self.notebook.select(frame)
        return frame

    def remove_tab(self, name):
        frame = self._tabs.pop(name, None)
        if frame is not None:
            self.notebook.forget(frame)
            frame.destroy()











#### Extra things that I may want to add later on. 
    #     self.n_clusters = tk.IntVar(value=3)
    #     self.method = tk.StringVar(value="kmeans")

    #     body = ttk.Frame(self, padding=15)
    #     body.grid(row=0, column=0)

    #     ttk.Label(body, text="Number of clusters:").grid(row=0, column=0, sticky="w", pady=4)
    #     ttk.Spinbox(body, from_=2, to=50, textvariable=self.n_clusters, width=8).grid(
    #         row=0, column=1, padx=(10, 0))

    #     ttk.Label(body, text="Method:").grid(row=1, column=0, sticky="w", pady=4)
    #     ttk.Combobox(body, textvariable=self.method, state="readonly",
    #                  values=["kmeans", "hierarchical", "dbscan", "Leiden Community Detection"], width=14).grid(
    #         row=1, column=1, padx=(10, 0))

    #     buttons = ttk.Frame(body)
    #     buttons.grid(row=2, column=0, columnspan=2, pady=(15, 0), sticky="e")
    #     ttk.Button(buttons, text="Cancel", command=self.destroy).grid(row=0, column=0, padx=(0, 8))
    #     ttk.Button(buttons, text="OK", command=self._ok).grid(row=0, column=1)

    #     self.bind("<Return>", lambda e: self._ok())
    #     self.bind("<Escape>", lambda e: self.destroy())

    #     self.grab_set()             # block clicks on the main window
    #     self.wait_window(self)      # pause here until this window is destroyed

    # def _ok(self):
    #     try:
    #         self.result = {
    #             "n_clusters": self.n_clusters.get(),
    #             "method": self.method.get(),
    #         }
    #     except tk.TclError:         # user typed something that isn't an integer
    #         return
    #     self.destroy()