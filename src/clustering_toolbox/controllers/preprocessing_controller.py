from tkinter import messagebox

from clustering_toolbox.GUIUtils import GUIUtils as GU
from clustering_toolbox.views.preprocessing_dialog import PreProcessingDialog
from clustering_toolbox.views.check_norm_tab import CheckNormTab

class PreProcessingController:
    def __init__(self, parent, bus):
        self.parent = parent
        self.bus = bus
        self.engine = GU()
        self.dialog =None

    def open_dialog(self):
        # don't stack duplicate windows if the button is clicked twice
        if self.dialog is not None and self.dialog.winfo_exists():
            self.dialog.lift()
            return
        self.dialog = PreProcessingDialog(self.parent, rows=[
            [("Remove Duplicates", self.remove_duplicates),
             ("Data Integrity", self.data_integrity),
             ("Check Normality", self.check_norm)],
        ])
    def _open_tab(self, name):
        """Add (or select) a tab called `name` and return its frame."""
        return self.dialog.add_tab(
            name,
            lambda nb: CheckNormTab(nb, title=name,
                                   on_close=lambda: self.dialog.remove_tab(name)))

    def remove_duplicates(self):
        messagebox.showinfo("BioClust", "Coming Soon")

    def data_integrity(self):
        messagebox.showinfo("BioClust", "Data Integrity")

    def check_norm(self):
        # messagebox.showinfo("BioClust", "Check Normality")
        tab = self._open_tab("Normality")