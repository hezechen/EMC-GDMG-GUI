import os
import subprocess
from .file_data_packager import package_output

from .material_buffer import MaterialBuffer
from .fvdam_simulation import python_exec


#TODO Implement this but without filing
def get_matlab_analysis(material_buffer: MaterialBuffer,destination_folder: str, loading_parameter=1):

    file_out = package_output(material_buffer)

    input_file_name = os.path.abspath(destination_folder+'material_input.fgm')
    with open(input_file_name,'w') as file:
        file.write(file_out)

    # eng = matlab.engine.start_matlab()

    # eng.clearvars(nargout=0)
    # eng.close('all',nargout=0)
    # eng.clc(nargout=0)

    # eng.workspace['file_input_title'] = input_file_name
    # eng.workspace['file_output_title']= os.path.abspath(destination_folder+'material_output_'+str(loading_parameter)+'.out')
    # eng.workspace['string_title']=os.path.abspath(destination_folder+'matlab_data')
    # eng.workspace['LOP']=loading_parameter
    # eng.workspace['load_initial'] = 0
    # eng.workspace['load_max'] = 0.0002
    # eng.workspace['incr_NUM'] = 1

    # eng.cd('matlab-src')
    # eng.fvdam_global_exec(nargout=0)
    
    arguments = [
        f"'{input_file_name}'",
        f"'{os.path.abspath(destination_folder+'material_output_'+str(loading_parameter)+'.out')}'",
        f"'{os.path.abspath(destination_folder+'matlab_data')}'",
        str(loading_parameter),
        str(0),
        str(0.0050),
        str(25)
    ]

    combined_arguments = ','.join(arguments)
    print(combined_arguments)
    python_exec(
    input_file_name,
    os.path.abspath(destination_folder + f'material_output_{loading_parameter}.out'),
    os.path.abspath(destination_folder + 'matlab_data'),
    loading_parameter,
    0,
    0.005,
    25
)
#     commands = [
#         'matlab',
#         '-batch',
#         f'python_exec({combined_arguments})'
       
#     ]
#     matlab_src_path = os.path.abspath(
#     os.path.join(os.path.dirname(__file__), '..', 'matlab-src')
# )




#     print("MATLAB source path:", matlab_src_path)
#     print("Path exists?", os.path.isdir(matlab_src_path))

#     process = subprocess.Popen(
#         commands,
#         cwd=matlab_src_path
#     )

    # return_code = process.wait()
    # print('Return Code', return_code)
    # subprocess.run(commands, cwd='matlab-src/')



    output_file = os.path.abspath(destination_folder + f'material_output_{loading_parameter}.out')
    data_folder = os.path.abspath(destination_folder + 'matlab_data')

    # Instead of subprocess, just call the function directly
    result = python_exec(input_file_name, output_file, data_folder, loading_parameter, 0, 0.005, 25)

    return result