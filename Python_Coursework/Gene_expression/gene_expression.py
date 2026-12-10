#Libraries needed
import numpy as np
import pandas as pd 
import matplotlib.pyplot as plt
import seaborn as sb
import glob as glob #to iterate over files in a folder
import os as os 
import argparse as ap
import scipy as sp
import pathlib


#defining thresholds in the data frame
p_value = 0.05
log2_threshold = 1

#Colours for the plot
colours = {"Upregulated": "#0D9488", "Downregulated": "#F97316", "Not Significant": "#D1D5DB"}

""""
function: load data
purpose: load deseq2 files into the script
Checks for specific columns in the data and if not raises a Value error. 
"""

def load_data(df):

#create the data frame
    df = pd.read_csv(df, sep = '\t')

#Error check to make sure data is formatted properly (is a Deseq2 file) - proper columns 
    required_columns = {
        "gene_id",
        "baseMean",
        "log2FoldChange",
        "pvalue",
        "padj"
    }
    #Check missing columns against columns in the dictionary 
    missing = required_columns - set(df.columns)
    #If missing riase a value error
    if missing:
        raise ValueError(
            f"Missing a required columns: {missing}"
        )

    return df
"""
function: label regulation for the data
purpose: attaches a new column that filters the data and labels it for upregulated, downregulated and not signififcant data. 
"""
#Function to label the df for regulated genes
def regulation(df, file, significant_directory):

    #Default not significant
    df['regulation'] = 'Not Significant'

    #Filter for upregulated genes
    #Has to be less than the p_value and greater than the log2 threshold
    up_reg= df[
        (df['padj'] < p_value) &
        (df['log2FoldChange'] > log2_threshold)
    ].copy() #.copy() creates a filtered data frame and avoids copy warning .loc() was annoying to use 
    #changes made in the originial data frame will not be reflected in the copy

    #Label as upregulated
    up_reg['regulation'] = 'Upregulated' #labels for the new column

#filter for downregulated genes 
#Has to be less than the p value and less than the -log 2 threshold
    down_reg = df[
        (df['padj'] < p_value) &
        (df['log2FoldChange'] < -log2_threshold) #down regulated threshold is -1
    ].copy()
#label as downregulated
    down_reg['regulation'] = 'Downregulated'

#filter for not significant values
    not_sig = df[
            (df['padj'] > p_value)].copy()

#The rest labeled as not significant
    not_sig['regulation'] = 'Not Significant'

    #create a tsv for each test with appended "regulation" column by combining the copied data frame of each
    #ignore the index pandas will make and dont sort the dat
    regulated_genes = pd.concat([up_reg, down_reg, not_sig], ignore_index = True, sort=False)

    #base = the part before the .txt file
    #Using os to understand file naming and routes to prevent hard-coding. 
    #uses the input file and retreives the basename
    base = os.path.basename(file)
    #replace the base name with blank
    base = base.replace(".deseq2.results.tsv", "")
    #make a directory called significant if there isnt one
    os.makedirs(os.path.join('significant'), exist_ok=True)
    #Name of the output file with _significant attachment
    output_file = os.path.join(significant_directory, f"{base}_significant.tsv")
    #write to tsv using the "output file" made earlier
    regulated_genes.to_csv(output_file, sep="\t", index=False)

    #return to use for summary statistics
    return regulated_genes, up_reg, down_reg
"""
function: summarise the appended data frame
purpose: creates a summary.txt file with necessary summaries of the data. 
"""

def summary_file(regulated_df, df, up_reg, down_reg, file_plot, summary_dir): #make sure to call the dependancies in the correct order as mentioned in main()
#Summary statistics 
    #count the length of the dataframe
    gene_count = len(df.index) #Total number of genes
    
    #Log value statistics - using pandas built in functions to do this
    max_log = regulated_df['log2FoldChange'].max()
    min_log = regulated_df['log2FoldChange'].min() 
    #range = min - max
    range_log2 = max_log - min_log
    median_log2 = regulated_df['log2FoldChange'].median()
    #easier to store this to use later
    ug = len(up_reg)
    dg = len(down_reg)

    #p_value statistcs 
    max_p = regulated_df['padj'].max()
    min_p = regulated_df['padj'].min()
    median_p = regulated_df['padj'].median()
    #significant genes = upregulated + downregulated genes
    sig_gene = ug + dg

#store into a dictionary to call later when writing the summary file
    summary_stats ={
        "gene_count" : gene_count,
        "max_log2": max_log, 
        "min_log2": min_log, 
        "range_log2": range_log2, 
        "median_log2": median_log2, 
        "upregulated": ug, 
        "downregulated": dg, 
        "max_p": max_p, 
        "min_p": min_p, 
        "median_p": median_p, 
        "significant_genes": sig_gene
                    }

    #write into a formatted .txt file
    base = os.path.basename(file_plot)
    #with open() - open a file to write the summary script and use the path of the summary_dir (summary directory)
    with open(summary_dir, 'a') as f: #use a to append! does not overwrite the file... w only writes onto the file
        #creates a new line = \n so the analyses are printed on different lines.
        #use {base} to make the heading of the summary the name of the .tsv data set being loaded
        #uses the base variable set up before 
        f.write(f"\n {base} \n") 
        for stat in summary_stats: #for statistic + value in summary_stats dictionary
            value = summary_stats[stat] #call the dictionary and cycle through each statistic in the dictionary
            f.write(f"{stat}: {value}\n") #new line here as well so each stat is on a different line
    
    return 

"""
function: generate a volcano plot
purpose: generates a volcano plot based on the filterd data frame
"""
#Function to plot for volcano
def volcano_plot(regulated_df, file_plot, plots_directory): #file_plot needed to pass the name of the document for labelling later
#volcano plots to visualise the significance and magnitude of changes in gene expression for each comparison
    
    #calculating -log10 transformed padj
    #padj values are really small so a -log transformation makes the values bigger and better to read as a plot. 
    
    regulated_df['n_log10_padj'] = -np.log10(regulated_df["padj"].clip(lower=1e-300)) #.clip(lower=1e-300) #.clip() - replace any value lower than 1e-300 with 1e-300

#ploting 
    sb.set_style("whitegrid") #better style

    #set the figure size
    fig, ax = plt.subplots(figsize = (6, 5))
    #volcano plot specifications
    volcano = sb.scatterplot(
        data=regulated_df,
        x = regulated_df["log2FoldChange"],
        y = regulated_df['n_log10_padj'],
        palette = colours,
        s = 4, #matplot lib function that sets the surface area of the dots to 4 (making the gene dots very tiny otherwise they would overlap too much)
        alpha = 0.8,
        hue = "regulation",
        ax=ax
    )
#plot labels
    plt.xlabel('Log 2 Fold Change')
    plt.ylabel('-log10padj')
    
#x and y limits for the printed graph
    ax.set_xlim(-30, 30)
    ax.set_ylim(0, 30) #changed the height of this as the graph was really small and had a few outliers stretching the plot

#threshold lines 
    #horizontal line at -log10(0.05) or p=0.05 which is the threshold of significance
    ax.axhline(-np.log10(0.05), color="#64748B", linewidth=0.8, linestyle="--", zorder=0)
    #vertical lines and x=1 and x=-1 which are the significant thresholds for 2 log change
    ax.axvline(x=-1, color="#64748B", linewidth=0.8, linestyle="--", zorder=0)
    ax.axvline(x=1, color="#64748B", linewidth=0.8, linestyle="--", zorder=0)
#Base name of the input to label the file
    base = os.path.basename(file_plot)
    #save the image produced
    base = base.replace("_significant.tsv", "") #returns the final component of the basename and now we also replace the .tsv part 
    #replace base name with empty string and insert only A_vs_D part
    plt.title(f"{base} volcano")
    plt.tight_layout()
    #store into variable to call later for saving the image
    name_volcano= os.path.join(plots_directory, f"{base}_volcano.png")
    #make a directory to save the plots if there isnt one already 
    os.makedirs("plots", exist_ok=True)
    plt.savefig(name_volcano) #save the figure 
    plt.close() # close to  make sure not to overwrite the plot in future steps

    return volcano, name_volcano
"""
function: generate a MA plot
purpose: generates a MA plot based on the filterd data frame
"""
#Function for a MA plot
def MA_plot(regulated_df, file_plots, plots_directory):
#MA plot to display the realtionship between the log fold change and mean expression 
   
    #calculating log transformed base mean 
    regulated_df['log_baseMean'] = np.log10(regulated_df["baseMean"].clip(lower=1e-300))#.clip(lower=1e-300) #.clip() - replace any value lower than 1e-300 with 1e-300

#Plotting settings for the MA plot
    MAplot = sb.scatterplot(
        data=regulated_df, 
        x=regulated_df["log_baseMean"], 
        y="log2FoldChange", 
        s = 4, #size of the dots...makes them really small
        alpha = 1.0,
        palette=colours,
        hue = "regulation"
     )
#x and y label
    plt.xlabel('log10(Base Mean Expression)')
    plt.ylabel('Log2 Fold Change')
    #save the image produced
    base = os.path.basename(file_plots)
    base = base.replace("_significant.tsv", "")
    plt.title(f"{base} MA")
    name_MA= os.path.join(plots_directory, f"{base}_MA.png")
    plt.tight_layout()
    plt.savefig(name_MA)
    plt.close()

    return MAplot, name_MA
"""
function: generate a Histogram plot
purpose: generates a histogram plot based on the filterd data frame
"""
#Function to make a histogram plot of pvalues
def histogram_plot(regulated_df, file_plots, plots_directory):
#Histogram of p-values to asses the distribution of statistical significance 
    fig, ax = plt.subplots(figsize = (6, 5))
#Plot settings
    histogram = sb.histplot(
        data=regulated_df,
        x = "pvalue",
        bins = 50 , 
        color='purple'
        )
    #x and y label
    plt.xlabel('Pvalue')
    plt.ylabel('frequency')
    #Base name for image saving
    base = os.path.basename(file_plots)
    base = base.replace("_significant.tsv", "")
    #save the image produced 
    name_hist= os.path.join(plots_directory, f"{base}_hist.png")
    plt.title(f"{base} P_value Histogram")
    plt.tight_layout()
    plt.savefig(name_hist)
    plt.close()

    return histogram, name_hist
"""
function: generate a heatmap plot
purpose: generates a heatmap plot based on the filterd data frame
"""
#Function to genenrate a heatmap
def heatmap_plot(regulated_df, file_plots, plots_directory):
#Heatmap of the top differentially expressed genes to illustrate gene expresssion patterns across the conditions
    #finding the top 30 genes from the upregulated/downregulated column
    #convert to numeric incase the data fram saves the log2foldchange/padj as character or string instead of numeric. 
    regulated_df["log2FoldChange"]= pd.to_numeric(regulated_df["log2FoldChange"], errors="coerce")
    regulated_df["padj"] = pd.to_numeric(regulated_df["padj"], errors = "coerce")
#Selecting the top 30 genes
    top_30 = (
        regulated_df[["padj", "log2FoldChange", "gene_id"]] #select p_adjusted, log2fold change and gene_id columns
        .dropna(subset=["padj"]) #drop NA if there are any missing values
        .sort_values("padj") #sort by padj 
        .head(30) #choose the top 30 values
    )
  
    #Indexing the genes (to use as labels) and selecting log2fold change columns to use as values. 
    heatmap_data = top_30.set_index("gene_id")[["log2FoldChange"]] 

#Plot settings
    fig, ax = plt.subplots(figsize = (5, 10))

    heatmap = sb.heatmap(
        data=heatmap_data, 
        cmap="RdBu_r", #cmap = colour map for the gradient of the heatmap
        center=0,
        annot=True, 
        fmt=".2f", #fmt = format = how the numbers are displayed inside heatmap cells. in this case 2 decimal places
        linewidths=0.5,
        yticklabels=True, 
        cbar_kws={"label": "log2 Fold Change"}, #Colourbar keyword arguments = used to add a label along the colourbar
    )
#x and y labels
    plt.xlabel('Log 2 Fold Change')
    plt.ylabel('Gene ID')
#Base name to save the image later
    base = os.path.basename(file_plots)
    base = base.replace("_significant.tsv", "")
    #save the image produced 
    name_heat= os.path.join(plots_directory, f"{base}_heat.png")
    plt.title(f"{base} Heatmap")
    plt.tight_layout()
    plt.savefig(name_heat)
    plt.close()
#end of script
    print('script ended')

    return heatmap, name_heat
"""
function: main function combining all the functions
purpose: combine all the functions to run as one function
"""
#Main function to call all the previous functions
def main ():
    """
    setting up a way for the user to input their working directory folder
    """
    #Creates a command line argument parser allowing user to input directory
    #This directory will be used hand and hand with the filenames and fileplots directory as reference for creating outputs 
    parser_input = ap.ArgumentParser(description = "DESQ2 Analysis")
    #Parser argument called --input_dir, required=TRUE forces the user no input a path
    #default = input...in the zip file theres a default folder = input with the .tsv files
    parser_input.add_argument("--input_dir", default='input', help='Please input a path to the directory containing the input DESEq 2 files (/your/directory/here/inputs)', required=True)
    #Parser argument called --outpu_dir for output files
    parser_input.add_argument("--output_dir", default='output', help='Output files from script', required=True)
    #reads all the passed arguments and stores them e.g. storing the directory
    arguments = parser_input.parse_args()
    #input directory stored as a path object 
    input_dir = pathlib.Path(arguments.input_dir)
    #output directory stored as a path object
    output_dir = pathlib.Path(arguments.output_dir)
    #Error incase the directory entered does not exist otherwise code wont tell you
    if not input_dir.exists():
        raise FileNotFoundError(
            f"No directory found: {input_dir}"
        )
    #Error incase the directory entered does not exist otherwise code would not tell you
    if not output_dir.exists():
        raise FileNotFoundError(
            f"No directory found: {output_dir}"
        )
    #Searches the directory for TSV input files - converted to list to perform the error check for later
    filenames = list(input_dir.glob("*.tsv"))
    #Error incase the folder has no files
    if len(filenames) == 0:
        print("No files found")
        return 

    #If everything is okay :)
    print(f"Found {len(filenames)} TSV files")

    #define the paths for the plot and significant directories outputs
    #i.e make a significant directory as a sub directory of wherever the output directory is. Same for the plots directory
    significant_directory = os.path.join(output_dir, "significant")
    plots_directory = os.path.join(output_dir, "plots")
   
    #make the directories for the outputs for significant files and plots
    #repeated step here just incase. 
    os.makedirs(significant_directory, exist_ok=True)
    os.makedirs(plots_directory, exist_ok=True)

    print("Starting script")

#Load in the data
#Using the "filenames" made earlier as a list of files it can load the data in as a loop allowing for multiple sequences at a time. 
#After that we just call each function.
#Important note while doing this, its important to pass "significant_directory" or "file" because these were used as fillers for the script to prevent hard-coding. Was hard to realise this the first time. 
#At the same time they need to be passed in order of how they were called in the actual function. Quite interesting stuff!
    for file in filenames:
        print(f"Now loading: {file}") #to check if the code would get stuck
        df = load_data(file)
        print("Data loaded successfully")
#calling Regulated genes 
        print(f"Now sorting: {file}")
        #label the regulated_df, up_reg and down_reg outputs of the regulation() function
        regulated_df, up_reg, down_reg  = regulation(df, file, significant_directory) #need to pass a data frame and not a string "file"
        print("Data sorted successfully")
#calling plots functions from the generated significant tables
        #getting the name of the input file
        base = os.path.basename(file)
        #replacing it with an empty string
        base = base.replace(".deseq2.results.tsv", "")
        #naming the new file and finding its location
        #os.path.join = literally "joining" directories...i.e using the significant directory made earlier and adding the new TSV there
        file_plot = os.path.join(significant_directory,f"{base}_significant.tsv")
    #Need to reread the csv because it was using the last returned data each time rather than new plot..im sure theres a better way to fix this in the actual return of the functions
    #Each plot needs direction to what directory so we pass the "plots_directory" here as well
        regulated_df = pd.read_csv(file_plot, sep='\t')
        print(f"Now plotting: {file_plot}") 
        volcano = volcano_plot(regulated_df, file_plot, plots_directory)
        MAplot = MA_plot(regulated_df, file_plot, plots_directory)
        histogram = histogram_plot(regulated_df, file_plot, plots_directory)
        heatmap = heatmap_plot(regulated_df, file_plot, plots_directory)
        print("All plots complete")
#calling Summary
        print(f"Now summarising: {file_plot}")
        #Summary directory to be used when saving the summary file in summary() function
        #Using a path string on where to put the summary. 
        summary_dir = output_dir / "summary.txt"
        summary = summary_file(regulated_df, df, up_reg, down_reg, file_plot, summary_dir)
        print("Data summarised succesfully")
    print("Script ended")

#Calling main function to run the script. 
if __name__ == "__main__":
    main()

