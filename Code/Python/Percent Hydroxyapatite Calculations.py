import os
import pandas as pd
import numpy as np
import tkinter as tk
from tkinter import simpledialog, messagebox, colorchooser
from sklearn.linear_model import LinearRegression
import matplotlib.pyplot as plt

# Function to open the Tkinter GUI
def open_gui():
    root = tk.Tk()
    root.title("CSV Bone Analysis Tool")

    # Set up Tkinter variables
    directory_var = tk.StringVar()
    data_directory_var = tk.StringVar()
    image_path_var = tk.StringVar()
    species_names = []
    specimen_numbers = []
    bone_names = []
    bone_colors = {}

    # Labels and input fields
    tk.Label(root, text="Input CSV files directory:").pack()
    tk.Entry(root, textvariable=directory_var, width=50).pack()

    tk.Label(root, text="Input directory containing CSV with specimen IDs").pack()
    tk.Entry(root, textvariable=data_directory_var, width=50).pack()

    tk.Label(root, text="Input directory where plots will be saved:").pack()
    tk.Entry(root, textvariable=image_path_var, width=50).pack()

    # Function to gather additional input
    def gather_input():
        # Collect directory inputs
        directory = directory_var.get()
        data_directory = data_directory_var.get()
        image_path = image_path_var.get()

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

        # Get bone names and colors
        bone_num = simpledialog.askinteger("Input", "Enter the number of bones analyzed:")
        for _ in range(bone_num):
            bone_name = simpledialog.askstring("Input", "Enter the name of each bone analyzed (case-sensitive):")
            bone_names.append(bone_name)
            color = colorchooser.askcolor(title=f"Choose color for {bone_name}")[1]
            bone_colors[bone_name] = color

        # Close the GUI window
        root.quit()
        root.destroy()
        
        # Process files
        process_files(directory, data_directory, image_path, species_names, specimen_numbers, bone_names, bone_colors)

    # Button to start processing
    tk.Button(root, text="Start Processing", command=gather_input).pack()

    root.mainloop()

# Function to process files
def process_files(directory, data_directory, image_path, species_names, specimen_numbers, bone_names, bone_colors):
    final_results_df = pd.DataFrame()

    # Loop through all CSV files in the directory
    for filename in os.listdir(directory):
        if filename.endswith(".csv"):
            file_path = os.path.join(directory, filename)
            
            # Read CSV file
            data = pd.read_csv(file_path, encoding='latin1')
            data.set_index('Material', inplace=True)

            # Calculating MPB for markers
            mpb25 = data.loc['clean_25', 'CumulativeSum'] / data.loc['clean_25', 'Count']
            mpb75 = data.loc['clean_75', 'CumulativeSum'] / data.loc['clean_75', 'Count']

            # Linear regression model for hydroxyapatite
            known = np.array([25, 75])
            MPB = np.array([mpb25, mpb75]).reshape(-1, 1)
            model = LinearRegression()
            model.fit(MPB, known)

            # Plotting markers
            plt.scatter(MPB, known, color='blue', label='Markers')
            plt.plot(MPB, model.predict(MPB), color='blue')

            bones = data[~data.index.str.contains('clean_25|clean_75')]
            bone_mpb_df = pd.DataFrame(columns=['Bone', 'MPB'])
            identification_df = pd.DataFrame(columns=['Species', 'Specimen'])

            # Match species and specimen based on filename
            species_match = next((species for species in species_names if species in filename), None)
            specimen_match = next((str(int(specimen)) for specimen in specimen_numbers if str(int(specimen)) in filename), None)
            if species_match and specimen_match:
                identification_df = pd.concat([identification_df, pd.DataFrame({'Species': [species_match], 'Specimen': [specimen_match]})], ignore_index=True)

            # Loop through bones and calculate MPBs
            for bone in bone_names:
                if bone in bones.index:
                    mpb = bones.loc[bone, 'CumulativeSum'] / bones.loc[bone, 'Count']
                    bone_color = bone_colors.get(bone, 'gray')  # Default to gray if no color chosen
                    bone_mpb_df = pd.concat([bone_mpb_df, pd.DataFrame({'Bone': [bone], 'MPB': [mpb], 'Color': [bone_color]})], ignore_index=True)

            bone_mpb_df.fillna(0, inplace=True)
            bone_mpb_df['Hydroxyapatite'] = model.predict(bone_mpb_df[['MPB']])

            # Plot bones with selected colors
            for idx, row in bone_mpb_df.iterrows():
                plt.scatter(row['MPB'], row['Hydroxyapatite'], color=row['Color'], label=row['Bone'])

            plt.title(f'% Hydroxyapatite {species_match} {specimen_match}')
            plt.xlabel('Mean Pixel Brightness')
            plt.ylabel('% Hydroxyapatite')
            plt.legend(loc='best')
            plt.savefig(os.path.join(image_path, f'% Hydroxyapatite {species_match} {specimen_match}.pdf'))
            plt.show()

            # Append results to final dataframe
            result_combined_df = pd.concat([identification_df, bone_mpb_df], axis=1).reindex(identification_df.index)
            final_results_df = pd.concat([final_results_df, result_combined_df], ignore_index=True)

    final_results_df = final_results_df.drop(columns='Color')
    output_file = os.path.join(directory, "MPB_results.csv")
    final_results_df.to_csv(output_file, index=False)
    messagebox.showinfo("Success", f"Results saved to {output_file}")

# Run the GUI application
open_gui()