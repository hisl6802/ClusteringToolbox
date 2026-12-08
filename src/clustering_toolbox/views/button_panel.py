from tkinter import ttk

class ButtonPanel(ttk.Frame):
    def __init__(self, parent, rows):
        """rows: list of rows, each a list of (label, callback) pairs."""
        super().__init__(parent, padding=10)
        ncols = max(len(row) for row in rows)

        for r, row in enumerate(rows):
            for c, (label, callback) in enumerate(row):
                ttk.Button(self, text=label, command=callback).grid(
                    row=r, column=c, padx=4, pady=4, sticky="ew"
                )

        # Equal-width columns so all buttons match
        for c in range(ncols):
            self.columnconfigure(c, weight=1, uniform="buttons")