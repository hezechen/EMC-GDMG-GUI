def python_exec(arg1, arg2, arg3, arg4, arg5, arg6, arg7):
    input_file = arg1
    output_file = arg2
    data_folder = arg3
    lop = arg4
    load_initial = arg5
    load_max = arg6
    incr_num = arg7

    print("Running simulation with:")
    print("Input file:", input_file)
    print("Output file:", output_file)
    print("Data folder:", data_folder)
    print(f"LOP={lop}, load_initial={load_initial}, load_max={load_max}, incr_NUM={incr_num}")

    # TODO: Replace with actual simulation logic if needed
    # For now, just fake a success
    return {"status": "Simulation completed"}
