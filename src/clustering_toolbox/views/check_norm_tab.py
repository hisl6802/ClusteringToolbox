import tkinter as tk
from tkinter import ttk
from clustering_toolbox.views.header import HeaderFrame
from clustering_toolbox.views.button_panel import ButtonPanel
import clustering_toolbox.config as config

class CheckNormTab(ttk.Frame):
    def __init__(self, parent, title, on_close):
        super().__init__(parent, padding = 10)
        self.columnconfigure(0, weight=1)
        self.rowconfigure(0, weight=1)

        ## Setting up the information for the boxes 
        transformList = config.transformList
        scaleList     = config.scaleList

        ## setting up the scaling methods for analysis.
        self.transform = tk.StringVar(value=transformList[0])
        self.scaling = tk.StringVar(value=scaleList[0])

        body = ttk.Frame(self, padding=15)
        body.grid(row=0, column=0)

        ttk.Label(body, text="Transformation:").grid(row=0, column=0, sticky="w", pady=4)
        ttk.Combobox(body, textvariable=self.transform, state="readonly",
                     values = transformList, width=14).grid(
                        row=0, column=1, padx=(10,0))

        ttk.Label(body, text="Scaling:").grid(row=1, column=0, sticky="w", pady=4)
        ttk.Combobox(body, textvariable=self.scaling, state="readonly",
                     values=scaleList, width=14).grid(
            row=1, column=1, padx=(10, 0))

        ttk.Label(self, text=title, font=("Helvetica", 14, "bold")).grid(
            row=0, column=0, sticky="w")
        ttk.Button(self, text="Close tab", command=on_close).grid(
            row=2, column=0, sticky="e", pady=(10, 0))
