import tkinter as tk
from tkinter import ttk
from clustering_toolbox import events
from clustering_toolbox.events import EventBus
from clustering_toolbox.controllers.main_controller import MainController
from clustering_toolbox.views.button_panel import ButtonPanel


### Creating the controller of the application
class App(tk.Tk):
    def __init__(self, screenName = None, baseName = None, className = "Tk", useTk = True, sync = False, use = None):
        super().__init__(screenName, baseName, className, useTk, sync, use)
        self.title("BioClust")
        self.geometry("500x400")
        self.minsize(300,200)

        self.columnconfigure(0, weight=1)
        self.rowconfigure(0, weight=1)

        ## This is the event handler that I will want to build out as I understand what is happenining more. 
        self.bus = EventBus()

        ### This will call in the main add controller
        self.controller = MainController(self, self.bus)

        ### call in the button panel
        self.buttons = ButtonPanel(self, rows=[
            [("Remove Duplicates", self.controller.remove_duplicates), ("Data Integrity", self.controller.data_integrity)]
            [("Clustering", self.controller.run_clustering)]])



        self.buttons.grid(row=0, column=0, sticky="ew")