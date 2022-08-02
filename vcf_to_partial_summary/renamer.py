import os
import re


for input_file in os.listdir("./input"):
    current_file_path = os.path.join("./input", input_file)
    new_name = current_file_path.replace(
        "Freebayes_on_patients_with_ref_", "Freebayes_on_patients_with_ref_tlr1")
    os.rename(current_file_path, new_name)
