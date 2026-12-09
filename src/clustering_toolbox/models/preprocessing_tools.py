import seaborn as sns
import matplotlib.pyplot as plt
import numpy as np
from clustering_toolbox import GuiBackground as GB
from tkinter import filedialog, messagebox, simpledialog


class PreprocessingTools():
    @staticmethod
    def normalityCheck(transform='None', scale='None', file=None):
        '''
        Input:
        A file in which you would like to check the normality of before performing any downstream analyses. 

        Output:
        A plot showing the comparison of pre and post normalization results. 
        '''

        #have user input the wanted file
        file = file or filedialog.askopenfilename()

        #read in the metabolites file, and reshape for the analysis
        data, col_groups = GB.readAndPreProcess(file=file,transform=transform,scale=scale,func='CC')
        dataOrig,cols =  GB.readAndPreProcess(file=file,transform='None',scale='None',func='CC')
        data = np.reshape(data,(data.size,1))
        dataOrig = np.reshape(dataOrig,(dataOrig.size,1))

        fig, axes = plt.subplots(1, 2, figsize=(10,5))
        go = sns.kdeplot(data=dataOrig,ax=axes[0])
        axes[0].set_title("Raw Data")
        axes[0].set_xlabel('Intensities')
        g = sns.kdeplot(data=data,ax=axes[1])
        axes[1].set_title("Transform and/or Scaled")
        axes[1].set_xlabel('Intensities')
        plt.savefig("Normalized.png",dpi=600,transparent=True)
        plt.show()