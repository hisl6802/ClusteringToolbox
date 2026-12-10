import seaborn as sns
import matplotlib.pyplot as plt
import numpy as np
from tkinter import filedialog, messagebox, simpledialog
import pandas as pd

### Import my libraries. 
from clustering_toolbox import GuiBackground as GB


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


    @staticmethod
    def dataIntegrity(file=None):
            '''
            The data integrity allows users to determine whether the first column 
            of data in a dataframe contains double decimals. This error mostly 
            arises when working with MetaboAnalyst results. 

            Input:

            file - input full path to the file, use tkinter's filedialog for 
            ease of getting file path. 

            Output: 
            
            This function outputs an excel file with corrected values, the original
            file name has  _corrected appended to the end. 

            '''

            #have user input the wanted file
            file = file or filedialog.askopenfilename()
            
            try: ## attempting to read in the csv file of interest. 
                volcano = pd.read_csv(file)
            except Exception as e:
                messagebox.showerror(title='Error',message=f'Failed to read in the csv file.\n{str(e)}')
                return
                
            # grab the first row of the volcano data (treat as a plain sequence,
            check = volcano.iloc[0]

            #create array that can save the fixed data and the data that did not need to be fixed
            correctedArray = np.zeros(check.shape[0])

            #search each of the volcano data rows to determine if they have double decimals.
            for i in range(check.shape[0]):
                # grab the value by position, not by label
                curVal = check.iloc[i]

                #reset the number of decimals to 0 before checking the string for decimal points
                decimal = 0

                #creating a string that will contain the corrected string
                corrected = ''

                #Determine if the value is a float to allow for determination of whether or not we need to check it for the appropriate value
                if isinstance(curVal,float) != True:
                    #Look through the strings to find data integrity issues. 
                    for j in range(len(curVal)):
                        #Check for decimals otherwise add the value to a string
                        value = curVal[j]
                        if value == '.':
                            decimal += 1
                            if decimal == 1:
                                corrected += value
                        else:
                            corrected += value
                            if j == len(curVal)-1:
                                try:
                                    correctedArray[i] = float(corrected)
                                except:
                                    messagebox.showinfo("BioClust", "Coming Soon")
                                    # logging.error(': Unable to convert values to floats. Make sure all data values are only contain decimals or numberic values')
                                    return
                        if decimal == 2:
                            correctedArray[i] = corrected
                            continue
                else:
                    #save the data that did not need to be corrected to the correctedArray
                    correctedArray[i] = curVal

            #Replace the values in the dataframe with the appropriate values
            volcano.iloc[0] = correctedArray
            del(correctedArray,i,curVal,decimal,corrected)

            finalSlash = 0
            for i in range(len(file)):
                #determine the location of the final / in the name
                if file[i] == '/':
                    finalSlash = i
            file = file[finalSlash+1:len(file)-5]
        
            #Replace the file name with the appropriate rename
            file += '_corrected.csv'
        
            #write to excel file
            volcano.to_csv(file,index=False)
            #send a message confirming the sucess of the 
            messagebox.showinfo(title="Success",message="Removed data integrity issues!!")
            
            return