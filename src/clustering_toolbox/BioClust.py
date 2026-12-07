# import multiprocessing
# multiprocessing.freeze_support() 
# import logging, time, os, webbrowser, matplotlib, config
# from collections import defaultdict
# import tkinter as tk
# from tkinter import *
from tkinter import ttk, messagebox, filedialog
# from GUIUtils import GUIUtils as GU
# import GuiBackground as GB
import tkinter as tk
from tkinter import ttk
from queue import Queue, Empty
import threading
import pandas as pd

class StatusFrame(ttk.Frame):
    def __init__(self, parent):
        super().__init__(parent, padding=(10, 4))
        self.columnconfigure(0, weight=1)

        self.message = tk.StringVar(value="No file loaded.")
        ttk.Label(self, textvariable=self.message, anchor="w").grid(
            row=0, column=0, sticky="ew"
        )

    def set(self, text):
        self.message.set(text)


### TableFrame Class so we can see the loaded in data
class TableFrame(ttk.Frame):
    MAX_ROWS = 100  # keep the widget responsive on big files

    def __init__(self, parent):
        super().__init__(parent, padding=10)
        self.columnconfigure(0, weight=1)
        self.rowconfigure(0, weight=1)

        self.tree = ttk.Treeview(self, show="headings")
        self.tree.grid(row=0, column=0, sticky="nsew")

        vsb = ttk.Scrollbar(self, orient="vertical", command=self.tree.yview)
        vsb.grid(row=0, column=1, sticky="ns")
        hsb = ttk.Scrollbar(self, orient="horizontal", command=self.tree.xview)
        hsb.grid(row=1, column=0, sticky="ew")
        self.tree.configure(yscrollcommand=vsb.set, xscrollcommand=hsb.set)

    def show(self, df):
        self.tree.delete(*self.tree.get_children())

        columns = [str(c) for c in df.columns]
        self.tree["columns"] = columns
        for col in columns:
            self.tree.heading(col, text=col)
            self.tree.column(col, width=100, minwidth=60, stretch=False)

        for row in df.head(self.MAX_ROWS).itertuples(index=False):
            self.tree.insert("", "end", values=list(row))

### This for actually reading in the the data of interest. 
class Model:
    def __init__(self):
        self.df: pd.DataFrame | None = None
        self.path: str | None = None

    def load(self, path: str) -> None:
        """Read a CSV into a DataFrame. Raises on failure."""
        self.df = pd.read_csv(path)
        self.path = path

    @property
    def is_loaded(self) -> bool:
        return self.df is not None

    @property
    def shape(self) -> tuple[int, int]:
        return (0, 0) if self.df is None else self.df.shape

### creating our first header window
class HeaderFrame(ttk.Frame):
    def __init__(self,parent):
        super().__init__(parent,padding=10)
        self.columnconfigure(0,weight=1)

        ttk.Label(self, text="BioClust", font=("TkDefaultFont", 16, "bold")).grid(
            row=0, column=0, sticky="w"
        )

### This is meant to help load in the files of interest. 
class LoaderFrame(ttk.Frame):
    def __init__(self, parent, on_load):
        super().__init__(parent, padding=10)
        self._on_load = on_load
        self.path = tk.StringVar()

        self.columnconfigure(1, weight=1)

        ttk.Label(self, text="Data file:").grid(row=0, column=0, padx=(0, 8))
        ttk.Entry(self, textvariable=self.path, state="readonly").grid(
            row=0, column=1, sticky="ew", padx=(0, 8)
        )
        ttk.Button(self, text="Browse...", command=self._browse).grid(row=0, column=2)

    def _browse(self):
        filename = filedialog.askopenfilename(
            title="Select data file",
            filetypes=[("CSV files", "*.csv"), ("All files", "*.*")],
        )
        if filename:  # empty string if the user cancels
            self.path.set(filename)
            self._on_load(filename)

### Creating the controller of the application
class App(tk.Tk):
    def __init__(self, screenName = None, baseName = None, className = "Tk", useTk = True, sync = False, use = None):
        super().__init__(screenName, baseName, className, useTk, sync, use)
        self.title("BioClust")
        self.geometry("500x400")
        self.minsize(300,200)

        ## made the class Model into a child of self. 
        self.model = Model() 

        ## creating the column for which the column header will reside. 
        self.columnconfigure(0,weight=1)
        self.rowconfigure(2, weight=1)

        ## adding in the header frame
        self.header = HeaderFrame(self)
        self.header.grid(row=0,column=0,sticky="ew")

        ## adding the loader frame
        self.loader = LoaderFrame(self, on_load=self.handle_load)
        self.loader.grid(row=1, column=0, sticky = "ew")

        ## setting up the table frame so I can visualize the loaded in data
        self.table = TableFrame(self)
        self.table.grid(row=2, column=0, sticky="nsew")

        ## setting up a status update 
        self.status = StatusFrame(self)
        self.status.grid(row=3, column=0, sticky="ew")

    def handle_load(self, filename):
        print(f"Selected: {filename}")
        try:
            self.model.load(filename)
        except Exception as e:
            self.status.show("Load failed.")
            messagebox.showerror("Load failed", str(e))
            return
        rows, cols = self.model.shape
        self.table.show(self.model.df)
        shown = min(rows, TableFrame.MAX_ROWS)
        self.status.set(f"Loaded {rows} rows x {cols} columns from {filename} (showing first {shown})")

if __name__ == "__main__":
    App().mainloop()
