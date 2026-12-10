from tkinter import messagebox

from clustering_toolbox.models.preprocessing_tools import PreprocessingTools as PT
from clustering_toolbox.views.preprocessing_dialog import PreProcessingDialog
from clustering_toolbox.views.check_norm_tab import CheckNormTab

class PreProcessingController:
    def __init__(self, parent, bus):
        self.parent = parent
        self.bus = bus
        self.engine = PT()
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


    def _open_norm_tab(self, name):
        """Add (or select) a tab called `name` and return its frame."""
        return self.dialog.add_tab(
            name,
            lambda nb: CheckNormTab(nb, title=name,
                                   on_close=lambda: self.dialog.remove_tab(name),
                                   on_run=self.run_norm))

    def run_norm(self, values):
        try: ## Running the normality check on the data. 
            result = self.engine.normalityCheck(
                transform=values["transform"],
                scale=values["scaling"]
            )

        except Exception as e:
            messagebox.showerror("Normality Check Function failed", str(e), parent=self.dialog)
            return
        

    def remove_duplicates(self):
        messagebox.showinfo("BioClust", "Coming Soon")

    def data_integrity(self):
        messagebox.showinfo("BioClust", "Data Integrity")
        try: ## try running the file for data integrity
            result = self.engine.dataIntegrity()

        except Exception as e:
            messagebox.showerror("Data Integrity Check Function failed", str(e), parent=self.dialog)
            return


    def check_norm(self):
        '''
        This function creates a tab that allows users to visualize their normalization results. 
        '''
        tab = self._open_norm_tab("Normality")