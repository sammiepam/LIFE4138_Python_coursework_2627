#!/usr/bin/env python3

"""
Description of code function: Series of functions to analyse growth data from a dataset. Creates summary variables (mean, SEM, SD). 
Creates an output graph based of the different groups in the dataset. 

Suggested Improvements: Save the information produced from calculate_summary i.e. the SDs and SEM in a new appended csv file to be used for later. 

"""
#Libraries to import
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt


#Input and output files 
INPUT_CSV = "growth_data.csv"
OUTPUT_PNG = "growth_plot.png"

#Group Order: control > pesticide
GROUP_ORDER = ["Control", "Pesticide"]

#Labelling the colours of the graphs for plotting
COLOURS = {
    "Control": "tab:blue",
    "Pesticide": "tab:orange"
}

#figure size and image quality variables to be called later
FIGURE_SIZE = (11, 7)
DPI = 300

#Showing indiviudal plot points of people in the group
SHOW_INDIVIDUALS = True
#Point size of the graphs
INDIVIDUAL_ALPHA = 0.15

#Error bar size
ERROR_BAR_CAPSIZE = 5


#Function to load csv into pandas data frame
def load_data(filename):
    #Read csv into pandas dataframe
    df = pd.read_csv(filename)

    #dictionary of required columns needed in the input file
    required_columns = {
        "group",
        "individual",
        "time",
        "length"
    }

    #Check if the data has the required..if not raise value error
    missing = required_columns - set(df.columns)

    #Value error raised with specific column missing 
    if missing:
        raise ValueError(
            f"Missing required columns: {missing}"
        )

    #converts length and time to numeric values and if there is an error to raise it
    df["time"] = pd.to_numeric(df["time"], errors="raise")
    df["length"] = pd.to_numeric(df["length"], errors="raise")

    #sorts the data frame in group > individual > time 
    df = df.sort_values(
        ["group", "individual", "time"]
    )

    return df


#Function to calculate summary of the data frame created in def load_data
def calculate_summary(df):
    #summary statstics. Sorted by group and time
    summary = (
        df.groupby(["group", "time"])
        .agg( #applies one or more summary operations. In this case: mean, sd and n
            mean=("length", "mean"), #Correction: changed calculation to "length" since "growth" column wasnt present
            sd=("length", "std"), #Standard deviation of length 
            n=("length", "count") #Count of length
        )
        .reset_index() #resets the index of the data frame and use the default one instead. This can remove one or more levels from the data frame if it has multiple indexes
    )

    #creates a column for standard error of the mean 
    summary["sem"] = (
        summary["sd"] / np.sqrt(summary["n"]) #Correction: this should be square root of n...can use numpy to do this
    )

    return summary 

#plot growth function inputs needed are df and summary df
def plot_growth(df, summary):
    #Set figure size of the plot
    fig, ax = plt.subplots(figsize=FIGURE_SIZE)

    #Loop to make the plot for control and pesticide groups
    for group in GROUP_ORDER:

        #Select the group df using the group column
        group_df = df[df["group"] == group]

        #Select the group column in the summary df 
        group_summary = summary[
            summary["group"] == group
        ].sort_values("time") #Sort by time

        #If empty print a warning and continue
        if group_df.empty:
            print(f"Warning: No data for group '{group}'")
            continue

        #Looks up group in the colours dictionary and if it cant find any colours it defaults to grey
        #Avoids rasing a Key Error
        colour = COLOURS.get(group, "grey")

        #If Show_individuals (TRUE) continue 
        if SHOW_INDIVIDUALS:
            #Creates a groupby from group_df individual
            #Loop through each individual (column = individual)
            #Create a plot for each individual length and time
            for individual, individual_df in group_df.groupby(
                "individual"
            ):
                #Line plot x= time and y = length using alpha of 0.15 
                ax.plot(
                    individual_df["time"],
                    individual_df["length"],
                    color=colour, #Colour set to the colours set up earlier
                    alpha=INDIVIDUAL_ALPHA,
                    linewidth=1
                )

        #Line plot that plots y and x with attached error bars
        #X = group summary time and y = group summary mean
        ax.errorbar(
            group_summary["time"],
            group_summary["mean"],
            yerr= group_summary["sem"], #Correction: matplot lib uses yerr for error bars
            fmt="o-", #setting line properties of the plot
            color=colour, #Colour based on the colour variable set earlier
            linewidth=2.5,
            markersize=5, #imploves the clarity of individual data points
            capsize=ERROR_BAR_CAPSIZE, #size of the error bar set earlier
            capthick=1.5,
            elinewidth=1.5,
            label=f"{group} (mean ± SEM)", 
            zorder=10 #controls the layering of the lienes in the plot in this case error bars are on top of everything in the plot
        )

    #Title for the plot with fontsize
    ax.set_title(
        "Growth: Control vs Pesticide",
        fontsize=16
    )
    #X and Y labels with font size
    ax.set_xlabel("Time (days)", fontsize=13)
    ax.set_ylabel("Length (mm)", fontsize=13)

    #Showing grid lines on the plot
    ax.grid(True, alpha=0.25)

    #Figure legend and font size
    ax.legend(fontsize=12)
    #automatically adjust spacing between and around plots so they fit into the figure area
    plt.tight_layout()

    #Save the figure as the same names set at the beginning
    plt.savefig(
        OUTPUT_PNG,
        dpi=DPI,
        bbox_inches="tight"
    )

    plt.show()

#Required to start the program
def main(): 
    df = load_data(INPUT_CSV) #Load the data into the script

    print(f"Loaded {len(df)} measurements") #Update user of the data frame loaded

    print("\nGroups:") #Print the number of croups from the data frame using .value_counts()
    print(df["group"].value_counts())

    summary = calculate_summary(df) #Calculat the summary of the data

    print("\nSummary statistics:") #Print the summary statistics generated
    print(summary)

    plot_growth(df, summary) #Run the plot growth function

    print(f"\nFigure saved to: {OUTPUT_PNG}") #Update the user on where the figure was saved

#Improvement: needed to add a way to call the function because the script was not running. 
if __name__ == "__main__":
    main()
