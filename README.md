# bioinf_tools

Add git as submodule:

    git@github.com:mesti90/bioinf_tools.git

Import everything to your python script:

    import sys
    sys.path.insert(0, "bioinf_tools/bin/")
    from basic_functions import *

Before running bioinf_tools, you should call:

python3 -m venv .bioinf_venv
source .bioinf_venv/bin/activate
pip install -r python3_requirements.txt

