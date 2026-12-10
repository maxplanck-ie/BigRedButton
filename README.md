Push the button, you won't believe what will happen next.

![The button, it will be pushed](button.png)

Mundanity, managed

---

"The Big Red Button" is a program for automated analysis of demultiplexed datasets. It ties in with other solutions that we've created and use to provide a complete loop from sample submission to returned QC metrics.

![The Big Red Button ecosystem](ecosystem.png)

The general steps of the `BigRedButton` pipeline (in python, the `BRB` or "be right back" module) are as follows:

1. Read in the configuration file (`~/BigRedButton.ini` and reimport the package).
2. Check for newly finished [demultiplexing runs](https://github.com/maxplanck-ie/TheWhoTheWhatTheHuh) (`BRB.findFinishedFlowcells()`). If there are none, then sleep.
3. For each newly demultiplexed run, contact Parkour to get the library types and organisms per library/sample.
4. Filter the Parkour results for what can currently be processed (see `~/BigRedButton.ini`).
5. Run an appropriate [Snakepipe](https://github.com/maxplanck-ie/snakepipes).
6. Send QC information back to Parkour (`BRB.ET.phoneHome()`).
7. Mark a flow cell as finished by touching `analysis.done`.

An analysis can be rerun by deleting `analysis.done` in the folder holding the demultiplexed results. The actual output is written only in the group directories (specifically, their `sequencing_data` directories).

The pipeline can be woken from sleep by sending it a `HUP` signal (e.g., `killall -HUP BigRedButton.py`).

The configuration file in the source directory should be copied to your home directory and modified to suite your needs (see the documentation in the file). Also, you should run `nohup BigRedButton.py &` to start the pipeline or use a `tmux` session, so it continues after you log out.

## Installation

Clone this repository and run the install script. It creates a version-named
conda env (e.g. `BRB_v1.6.0`) from the latest git tag and installs
BigRedButton into it, so the reported version always matches what's running
and older releases stay available side by side.

 > git clone https://github.com/maxplanck-ie/BigRedButton.git
 > cd BigRedButton  
 > ./install_brb.sh  
 > VERSION=$(git tag -l | tail -1)
 > conda activate BRB_${VERSION}

## Running

Fill in the BigRedButton.ini file appropriately. By default the config file is expected to be in ~/configs/BigRedButton_prod.ini.

 > BigRedButton

or 

 > BigRedButton -c /path/to/config.ini


> [!NOTE]
> If you get `LookupError: setuptools-scm was unable to detect version`. Ensure that git is available on the conda environment you've just activated: `conda install git`.

Additional tools

1. BRB expects snakePipes is already installed and defined in the config file
2. In addition, it expects the [10X_snakepipe repository](https://github.com/maxplanck-ie/10X_snakepipe) also defined in the config file

