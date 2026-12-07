import os
import json
import subprocess

folder = "data/jsonfiles_event_LudgerWirtz"
models = []

for filename in os.listdir(folder):
    if filename.endswith(".json") and filename != "models.json":
        path = os.path.join(folder, filename)
        print(f"Compiling {path}...")
        subprocess.run(["python3", "compile_material.py", path])
        
        with open(path, "r") as f:
            data = json.load(f)
            name = data.get("name", filename)
            
        models.append({"file": filename, "name": name})

with open(os.path.join(folder, "models.json"), "w") as f:
    json.dump(models, f, indent=4)
