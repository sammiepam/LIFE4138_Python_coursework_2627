###
###
###
library(dplyr)
library(tidyr)
library(ggplot2)

#Variables
INPUT_CSV <- "growth_data.csv"
OUTPUT_PNG <- "growth_plot.png"
GROUP_ORDER <- c("Control", "Pesticide")
COLOURS <- c(
  "Control" = "#1f77b4", #blue in hex
  "Pesticide" = "#ff7f0e" #orange in hex
)

#Figure size variables
FIGURE_SIZE <- c(11,7)
DPI <- 300

#Plot specifications
SHOW_INDIVIDUALS <- TRUE
INDIVIDUAL_ALPHA <- 0.15
#Error bar size
ERROR_BAR_CAPSIZE = 0.2

#Function to load csv into script
load_data <- function(filename) {
  
  df <- read.csv(filename) 
  
  #required columns 
  required_columns <- c(
    "group", 
    "individual", 
    "time", 
    "length"
  )
  
  #check if the data has the required columns 
  missing <-setdiff(required_columns, names(df))
  #If length of the missing columns is more than zero then raise and error and stop the script
  if(length(missing) > 0) {
    stop(
      paste(
        "Missing required columns:",
        paste(missing, collapse = ",")
      )
    )
  }
  
  #Convert length and time to numeric values. 
  df <- df %>% mutate_at(c('time', 'length'), as.numeric)
  
  #Sort the data frame
  df <- df %>%
    arrange(group, individual, time)
  
  return(df)
}

#Function to generate the summary of the data frame. 
calculate_summary <- function(df) {
  #summary group_by of group and time
  summary <- df %>% 
    group_by(group, time) %>% 
    summarise(
      mean_length = mean(length), #mean length calculation now mean_length
      sd_length = sd(length), #sd length calculation no sd_lenght
      n = n(),
      .groups = "drop" #removes grouping structure and returns an ungrouped table
    )
  
  #column for SEM
  summary$sem <- summary$sd_length /sqrt(summary$n)
  
  return(summary)
}

#Generate plots for plot growth
plot_growth <- function(df, summary) {
  #Empty plot here to add lines to it later during the plot
  growth_plot <- ggplot()
  #For loop for the plots
  for (group in GROUP_ORDER){
    group_df <- df %>% #filter the data frame for group into a new df
      filter(group == !!group)
      
    group_summary <- summary %>% #filter the summary_df for group into a new summary_df
      filter(group == !!group) %>%
      arrange(time) #arrange by the column 'time'
    #Error check..if group_df has 0 columns then stop the script and call a warning. 
    if (length(group_df) == 0) {
      stop(
        paste(
          "Warning: no data for:", 
          paste(group, collapse = ",")
        )
      )
    }
    #Colours to be used for the plot. 
    #If the group is not in the group dictionary created then default to 'grey'
    colours <- COLOURS[group]
    if (is.na(colours)) {
        colour <- 'grey'
      }
    #If loop to plot each individual
    if (SHOW_INDIVIDUALS) {
      #All colours are refrenced using the colours vector made earlier
      #Add the individual line using geom_line() for the individuals in the group. Done by specifying group = individual
     growth_plot <- growth_plot + geom_line(
       data = group_df, aes(x=time, y= length, group=individual), colour=colours, alpha=INDIVIDUAL_ALPHA, linewidth=0.5)
      #Add the error bar using the group_summary data and SEM made in the previous function. 
     growth_plot <- growth_plot + geom_errorbar(
       data= group_summary, aes(x=time, y=mean_length, ymin=mean_length - sem, ymax = mean_length + sem), colour = colours, width = ERROR_BAR_CAPSIZE, linewidth = 0.5)
      #Add the group_summary line using the group_summary data
     growth_plot <- growth_plot + geom_line(
       data = group_summary, aes(x=time, y=mean_length), colour=colours, linewidth = 0.7)
     #Finally. adding the point of the error bars using geom_point and group_summary data
     growth_plot <- growth_plot + geom_point(
       data = group_summary, aes(x=time, y = mean_length), colour = colours, size = 0.7)
     }
    #All points and linewidths were changed to make the graph more appealing and closer to python output
  #Adding the labels and theme outside of if loop
  growth_plot <- growth_plot + labs(
    title = "Growth: Control vs Pesticide", 
    x = 'Time (days)', 
    y = 'Lengths (mm)'
  ) + theme_minimal() + theme( #Theme added to match more closely to the python graph
    plot.title = element_text(size = 16, face = 'bold'),
    axis.title = element_text(size = 13),
    panel.grid.major = element_line(linewidth = 0.25), 
    legend.text = element_text(size =12))
  #Saving the output
  ggsave(OUTPUT_PNG, plot = growth_plot, dpi=300, height = 9, width=11)
    
  } 
  return(growth_plot)
}  

#Function to run the script 
main <- function(input) {
  #Load data 
  df <- load_data(INPUT_CSV)
  #summary of the data frame 
  summary <- calculate_summary(df)
  #plot the graph 
  graphs <- plot_growth(df, summary)
  
  return(df, summary, graphs)
}

#Run the script
main(INPUT_CSV)