from tkinter import ttk

class HeaderFrame(ttk.Frame):
    def __init__(self, parent, title, subtitle=None):
        super().__init__(parent, padding=(15, 12, 15, 4))
        self.columnconfigure(0, weight=1)

        ttk.Label(self, text=title, font=("Helvetica", 24, "bold")).grid(
            row=0, column=0, sticky="n"
        )
        if subtitle:
            ttk.Label(self, text=subtitle, font=("Helvetica", 12)).grid(
                row=1, column=0, sticky="n"
            )

        ttk.Separator(self, orient="horizontal").grid(
            row=2, column=0, sticky="n", pady=(8, 0)
        )