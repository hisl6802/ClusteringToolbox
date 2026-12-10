from tkinter import messagebox

from clustering_toolbox.models.clustering import Clustering as Cl
from clustering_toolbox.views.cluster_dialog import ClusterDialog
# from clustering_toolbox.views.check_norm_tab import CheckNormTab

class ClusterController:
    def __init__(self, parent, bus):
        self.parent = parent
        self.bus = bus
        self.engine = Cl()
        self.dialog = None

    def open_dialog(self):
        # don't stack duplicate windows if the button is clicked twice
        if self.dialog is not None and self.dialog.winfo_exists():
            self.dialog.lift()
            return
        self.dialog = ClusterDialog(self.parent, rows=[
            [("Create Agglomerative Clustergram", self.agglo_cg), ### This should point to the create a clustergram button. 
             ("Compare Linkage Functions", self.comp_link),
             ("Ensemble Clustering", self.ensemble)],
             [("Clustering Validation Methods", self.val_clusters), ### this should point to the validation clusters button, the monoclustering validation methods, and MST optimization.  
              ("Cluster Selection", self.agglo_cg), 
              ("External Metrics", self.external)]
        ])


    # def _open_norm_tab(self, name):
    #     """Add (or select) a tab called `name` and return its frame."""
    #     return self.dialog.add_tab(
    #         name,
    #         lambda nb: CheckNormTab(nb, title=name,
    #                                on_close=lambda: self.dialog.remove_tab(name),
    #                                on_run=self.run_norm))

    # def run_norm(self, values):
    #     try: ## Running the normality check on the data. 
    #         result = self.engine.normalityCheck(
    #             transform=values["transform"],
    #             scale=values["scaling"]
    #         )

    #     except Exception as e:
    #         messagebox.showerror("Normality Check Function failed", str(e), parent=self.dialog)
    #         return


    def agglo_cg(self):
        messagebox.showinfo("BioClust", "Creating aggolomerative clustergram")        
    def comp_link(self):
        messagebox.showinfo("BioClust", "Compare linkage functions")  
    def ensemble(self):
        messagebox.showinfo("BioClust", "Ensemble Clustering")  
    def val_clusters(self):
        messagebox.showinfo("BioClust", "Validate clusters")  
    def clust_sel(self):
            messagebox.showinfo("BioClust", "Cluster Selection")  
    def external(self):
        messagebox.showinfo("BioClust", "Cluster Selection")  


    # def data_integrity(self):
    #     messagebox.showinfo("BioClust", "Data Integrity")
    #     try: ## try running the file for data integrity
    #         result = self.engine.dataIntegrity()

    #     except Exception as e:
    #         messagebox.showerror("Data Integrity Check Function failed", str(e), parent=self.dialog)
    #         return


    # def check_norm(self):
    #     '''
    #     This function creates a tab that allows users to visualize their normalization results. 
    #     '''
    #     tab = self._open_norm_tab("Normality")