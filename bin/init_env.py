# set path ------------------------------------------
import os
project_dir = os.path.dirname(__file__)
raw_dir = os.path.join(project_dir,"raw-data")
process_dir = os.path.join(project_dir,"process-data")
output_dir = os.path.join(project_dir,"output-results")
temp_dir = os.path.join(project_dir,"temp-data")
bin_dir = os.path.join(project_dir,"bin")
script_dir = os.path.join(project_dir,"workflow-scripts")
work_dir = output_dir


# library and set default parameter  ----------------


# print tips ---------------------
# cat(sprintf("Set the default path and source build-in functions: \nproject_dir = %s \nraw_dir <- %s \nprocess_dir <- %s \noutput_dir <- %s \ntemp_dir <- %s \nscript_dir <- %s \nwork_dir <- %s \n",
#             project_dir,raw_dir,process_dir,output_dir,temp_dir,script_dir,work_dir))
# print("The current work directory is : %s \n", os.getcwd())
