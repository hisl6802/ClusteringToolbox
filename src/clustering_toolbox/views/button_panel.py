from tkinter import ttk

class ButtonPanel(ttk.Frame):
    def __init__(self, parent, rows):
        """actions: list of (label, callback) pairs."""
        super().__init__(parent, padding=10)
        for r, row in enumerate(rows):
            for col, (label, callback) in enumerate(row):
                ttk.Button(self, text=label, command=callback).grid(
                    row=r, column=col, padx=(0, 8)
                )

        ### make sure the buttons are equally spread out for good visualization. 
        for c in range(max(len(row) for row in rows)):
            self.columnconfigure(c, weight=1, uniform="buttons")