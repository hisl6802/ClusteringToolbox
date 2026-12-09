from tkinter import messagebox
from clustering_toolbox.GUIUtils import GUIUtils as GU
from clustering_toolbox.views.cluster_dialog import ClusterDialog
from clustering_toolbox.views.preprocessing_dialog import PreProcessingDialog


class MainController:
    def __init__(self, parent, bus):
        self.parent = parent
        self.bus = bus
        self.engine = GU()

    def preprocessing(self):
        dialog = PreProcessingDialog(self.parent)

        if dialog.result is None:
            return 

    def remove_duplicates(self):
        messagebox.showinfo("BioClust", "Coming Soon")

    def data_integrity(self):
        messagebox.showinfo("BioClust", "Data Integrity")

    def check_norm(self):
        messagebox.showinfo("BioClust", "Check Normality")

    def comp_link(self):
        messagebox.showinfo("BioClust", "Comp. Linkage Functions")

    def run_clustering(self):
        dialog = ClusterDialog(self.parent)
        if dialog.result is None:
            return 
        
        try:
            self.engine.run(**dialog.result)
        except Exception as e:
            messagebox.showerror("Clustering failed",str(e))

    def validate_clusters(self):
        messagebox.showinfo("BioClust", "Validate Clusters")

    def monoclustering_val(self):
        messagebox.showinfo("BioClust", "Mono-Validate Clusters")

    def group_medians(self):
        messagebox.showinfo("BioClust","Group Medians")
         
    def ensemble(self):
        messagebox.showinfo("BioClust", "ECCO")

    def P2P(self):
        messagebox.showinfo("BioClust", "P2P")

    def compoundID(self):
        messagebox.showinfo("BioClust", "Comnpound ID")

    def coOcc_hm(self):
        messagebox.showinfo("BioClust", "Co-occurence heatmap")

    def selectedClustersFig(self):
        messagebox.showinfo("BioClust", "Clust Fig.")

    def clustSelect(self):
        messagebox.showinfo("BioClust", "clust selection")

    def heatmapAnalysis(self):
        messagebox.showinfo("BioClust", "heatmap analysis")

    def buildANOVAheatmap(self):
        messagebox.showinfo("BioClust", "ANOVA HM")

    def CIs_t_test(self):
        messagebox.showinfo("BioClust", "CIs")

    def mst_opt(self):
        messagebox.showinfo("BioClust", "MST")

    def EnzymeLookUp(self):
        messagebox.showinfo("BioClust", "Enzymes")

    def metaboFiles(self):
        messagebox.showinfo("BioClust", "MetaboFileGen")

    def rnaSeqDEGs(self):
        messagebox.showinfo("BioClust", "rnaSeq")

    def Gene_to_pw(self):
        messagebox.showinfo("BioClust", "gene-to-path")

    def externalMetrics(self):
        messagebox.showinfo("BioClust", "externalClustMets")

    def VIP_msms(self):
        messagebox.showinfo("BioClust", "VIP")

    def help(self):
        messagebox.showinfo("BioClust", "help")
    
    