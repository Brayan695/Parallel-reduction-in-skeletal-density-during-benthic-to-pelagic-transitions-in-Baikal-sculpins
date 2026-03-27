import os
import pandas as pd
import tkinter as tk
from tkinter import simpledialog, messagebox

# Function to open the Tkinter GUI
def open_gui():
    root = tk.Tk()
    root.title("CSV Analysis Tool")
    
    # Set up Tkinter variables
    directory_var = tk.StringVar()
    output_directory_var = tk.StringVar()
    data_directory_var = tk.StringVar()
    species_names = []
    specimen_numbers = []

    # Labels and input fields
    tk.Label(root, text="Input CSV files directory:").pack()
    tk.Entry(root, textvariable=directory_var, width=50).pack()

    tk.Label(root, text="Input directory for extracted results:").pack()
    tk.Entry(root, textvariable=output_directory_var, width=50).pack()

    tk.Label(root, text="Input directory containing CSV with specimen IDs").pack()
    tk.Entry(root, textvariable=data_directory_var, width=50).pack()

    # Function to gather additional input
    def gather_input():
        # Collect directory inputs
        directory = directory_var.get()
        output_directory = output_directory_var.get()
        data_directory = data_directory_var.get()

        # Load specimen numbers if a CSV is provided, otherwise get user input for specimen IDs
        if data_directory.lower() != 'no csv':
            data = pd.read_csv(data_directory)
            specimen_numbers.extend(data['Specimen Number'].tolist())
        else:
            specimen_num_length = simpledialog.askinteger("Input", "Enter the number of specimens scanned:")
            for _ in range(specimen_num_length):
                ID = simpledialog.askstring("Input", "Enter ALL specimen IDs ONE-BY-ONE:")
                specimen_numbers.append(ID)
        
        # Get species names
        species_num = simpledialog.askinteger("Input", "Input the number of species analyzed:")
        for _ in range(species_num):
            name = simpledialog.askstring("Input", "Enter species name as written on CSV file (case-sensitive):")
            species_names.append(name)

        # Close the GUI window
        root.quit()
        root.destroy()
        
        # Process files
        process_files(directory, output_directory, species_names, specimen_numbers)

    # Button to start processing
    tk.Button(root, text="Start Processing", command=gather_input).pack()

    root.mainloop()

# Function to process files
def process_files(directory, output_directory, species_names, specimen_numbers):
    final_threshold_df = pd.DataFrame()

    # Loop through all CSV files in the directory
    for filename in os.listdir(directory):
        if filename.endswith(".csv"):
            file_path = os.path.join(directory, filename)
            
            # Read CSV file
            data = pd.read_csv(file_path, encoding='latin1')
            
            # Labeling rows
            data.set_index('Material', inplace=True)

            # Calculating MPB for markers
            mpb25 = data.loc['clean_25', 'CumulativeSum'] / data.loc['clean_25', 'Count']
            mpb75 = data.loc['clean_75', 'CumulativeSum'] / data.loc['clean_75', 'Count']

            identification_df2 = pd.DataFrame(columns=['Species', 'Specimen'])
            marker_min_max = pd.DataFrame(columns=['Minimum (10%)', 'Maximum (90%)'])

            # Match species and specimen based on the filename
            species_match = next((species for species in species_names if species in filename), None)
            specimen_match = next((str(int(specimen)) for specimen in specimen_numbers if str(int(specimen)) in filename), None)
            if species_match and specimen_match:
                identification_df2 = pd.concat([identification_df2, pd.DataFrame({'Species': [species_match], 'Specimen': [specimen_match]})], ignore_index=True)
            
            # Calculate Min/Max Thresholds
            min_val = ((mpb75 - mpb25) / 50) * 10 + (mpb25 / ((mpb75 - mpb25) / 50))
            max_val = ((mpb75 - mpb25) / 50) * 90 + (mpb25 / ((mpb75 - mpb25) / 50))
            marker_min_max = pd.concat([marker_min_max, pd.DataFrame({'Minimum (10%)': [min_val], 'Maximum (90%)': [max_val]})], ignore_index=True)

            # Concatenate results
            thresholds_df = pd.concat([identification_df2, marker_min_max], axis=1).reindex(identification_df2.index)
            final_threshold_df = pd.concat([final_threshold_df, thresholds_df], ignore_index=True)

    # Save results to CSV
    output_file = os.path.join(output_directory, "Threshold_results.csv")
    final_threshold_df.to_csv(output_file, index=False)
    messagebox.showinfo("Success", f"Thresholds saved to {output_file}")

# Run the GUI application
open_gui()