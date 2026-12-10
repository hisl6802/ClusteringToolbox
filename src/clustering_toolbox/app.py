import tkinter as tk
from tkinter import ttk
from clustering_toolbox import events
from clustering_toolbox.events import EventBus
from clustering_toolbox.controllers.main_controller import MainController
from clustering_toolbox.controllers.preprocessing_controller import PreProcessingController
from clustering_toolbox.controllers.cluster_controller import ClusterController
from clustering_toolbox.views.button_panel import ButtonPanel
from clustering_toolbox.views.header import HeaderFrame

### Creating the controller of the application
class App(tk.Tk):
    def __init__(self, screenName = None, baseName = None, className = "Tk", useTk = True, sync = False, use = None):
        super().__init__(screenName, baseName, className, useTk, sync, use)
        self.title("BioClust")

        self.columnconfigure(0, weight=1)
        self.rowconfigure(1, weight=1)      # was 0: the stretchy row is now below the header

        self.header = HeaderFrame(self, title="BioClust", subtitle="Clustering toolbox for biological data")
        self.header.grid(row=0, column=0, sticky="n")

        ## This is the event handler that I will want to build out as I understand what is happenining more. 
        self.bus = EventBus()

        ### creating the controllers for each part. 
        self.controller =           MainController(self, self.bus)
        self.pre_controller =       PreProcessingController(self, self.bus)
        self.cluster_controller =   ClusterController(self,self.bus)

        ### call in the button panel
        self.buttons = ButtonPanel(self, rows=[
            [("Preprocessing", self.pre_controller.open_dialog),                ("Clustering Analysis",self.cluster_controller.open_dialog)],
            [("Create Clustering", self.controller.run_clustering),             ("Validation Clusters", self.controller.validate_clusters),   ("Monoclustering val.",self.controller.monoclustering_val),  ("Group Medians",self.controller.group_medians)],
            [("Ensemble Clustering", self.controller.selectedClustersFig),      ("Peaks to Pathways", self.controller.P2P),                   ("Compound ID",self.controller.compoundID),                  ("CoOcc Heatmap",self.controller.coOcc_hm)],
            [("Selected Clusters Figure", self.controller.selectedClustersFig), ("Cluster Selection", self.controller.clustSelect),           ("Heatmap Analysis",self.controller.heatmapAnalysis),        ("Build ANOVA Heatmap",self.controller.buildANOVAheatmap)],
            [("CIs for t-tests", self.controller.CIs_t_test),                   ("MST Optimization", self.controller.mst_opt),                ("Enzyme Look Up",self.controller.EnzymeLookUp),             ("Metaboanalyst File Gen.",self.controller.metaboFiles)],
            [("RNA-seq Deglist", self.controller.rnaSeqDEGs),                   ("Gene->Pathways", self.controller.Gene_to_pw),               ("External Metrics",self.controller.externalMetrics),        ("VIP (MS/MS)",self.controller.VIP_msms)],
            [("Help", self.controller.help)],
            ])

        self.buttons.grid(row=1, column=0, sticky="ew")

        ## Updating the app so that it can resize itself how it wishes to. 
        self.update_idletasks()
        self.minsize(self.winfo_reqwidth(), self.winfo_reqheight())
        self.geometry(f"{self.winfo_reqwidth()}x{self.winfo_reqheight()}")