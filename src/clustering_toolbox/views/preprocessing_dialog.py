import tkinter as tk
from tkinter import ttk
from clustering_toolbox.views.header import HeaderFrame
from clustering_toolbox.views.button_panel import ButtonPanel


class PreProcessingDialog(tk.Toplevel):
    def __init__(self, parent, rows):
        super().__init__(parent)
        self.title("Preprocessing")
        self.transient(parent)
        self.minsize(500, 300)          # no resizable(False, False), see note below

        self.columnconfigure(0, weight=1)
        self.rowconfigure(1, weight=1)

        self.header = HeaderFrame(
            self, title="Preprocessing",
            subtitle="Data in features (rows) by samples (columns)")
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