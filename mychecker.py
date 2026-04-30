import os
import numpy
import AMSS_NCKU_Input as input_data
import matplotlib.pyplot as plt

def check_accuracy(actual_path: str, sample_path: str, step: int = 100, log_path: str = None):
    """
    Compare actual_data and sample_data using the RMS formula:
        RMS = sqrt( mean( (|r1 - r2| / max(r1, r2))^2 ) )

    Behavior:
      - Always compare all available rows (no comp_len)
      - Always print intermediate outputs (no verbose)
      - Every <step> rows print RMS
      - Output as a horizontal table:
            row 1: step indices
            row 2: RMS values
      - At the end, check whether final RMS < 1%
    """

    # collect outputs so we can both print them and write to a log file
    out_lines = []
    def _log(msg=""):
        # ensure msg is a string and ends with a single newline in the collected lines
        s = str(msg)
        print(s)
        out_lines.append(s + ("\n" if not s.endswith("\n") else ""))

    _log("Checking accuracy...")
    _log(f"  Actual result : {actual_path}")
    _log(f"  Sample result : {sample_path}")

    actual = numpy.loadtxt(actual_path)
    sample = numpy.loadtxt(sample_path)

    # Number of rows to compare
    M = min(len(actual), len(sample))
    _log(f"  Comparing total {M} rows.")

    actual = actual[:M]
    sample = sample[:M]

    puncture_num = input_data.puncture_number
    coord_cols = puncture_num * 3   # x,y,z per BH

    if actual.shape[1] < 1 + coord_cols or sample.shape[1] < 1 + coord_cols:
        raise ValueError(
            f"Input files do not have enough columns (need >= {1 + coord_cols})."
        )

    # Drop first column (time), keep coordinates
    actual_coords = actual[:, 1:1 + coord_cols]
    sample_coords = sample[:, 1:1 + coord_cols]

    # prepare names: p1_x, p1_y, p2_x, p2_y, ...
    coord_names = []
    col_indices = []
    for p in range(puncture_num):
        x_idx = 3*p + 0
        y_idx = 3*p + 1
        coord_names.append(f"p{p+1}_x")
        coord_names.append(f"p{p+1}_y")
        col_indices.append(x_idx)
        col_indices.append(y_idx)

    step_indices = []
    rms_table = []

    def compute_rms_per_cols(ac_block, sc_block):
        # ac_block/sc_block shape (k, coord_cols)
        res = []
        for idx in col_indices:
            a = ac_block[:, idx]
            s = sc_block[:, idx]
            diff = numpy.abs(a - s)
            denom = numpy.maximum(a, s)
            denom[denom == 0] = 1e-14
            frac = diff / denom
            rms_frac = numpy.sqrt(numpy.mean(frac**2))
            res.append(rms_frac * 100.0)  # convert to percent
        return numpy.array(res)

    # Compute at each step
    for k in range(step, M + 1, step):
        ac = actual_coords[:k]
        sc = sample_coords[:k]
        rms_per = compute_rms_per_cols(ac, sc)
        step_indices.append(k)
        rms_table.append(rms_per)

    # final (ensure last point M included)
    if len(step_indices) == 0 or step_indices[-1] != M:
        ac = actual_coords[:M]
        sc = sample_coords[:M]
        rms_per = compute_rms_per_cols(ac, sc)
        step_indices.append(M)
        rms_table.append(rms_per)
    else:
        rms_per = rms_table[-1]

    # Print horizontal table: header then rows of values
    _log("\n=== RMS TABLE (percent) ===")
    header = "rows".rjust(8)
    for name in coord_names:
        header += " " + name.rjust(12)
    _log(header)
    for r, vals in zip(step_indices, rms_table):
        line = f"{r:8d}"
        for v in vals:
            line += f" {v:12.6e}"
        _log(line)

    final_vals = rms_table[-1]
    # Check all < 1%
    ok_mask = final_vals < 1.0
    all_ok = bool(numpy.all(ok_mask))

    _log("\nFinal RMS percentages:")
    for name, v, ok in zip(coord_names, final_vals, ok_mask):
        _log(f"  {name:8s}: {v:8.6f}%  -> {'OK' if ok else 'FAIL'}")

    if all_ok:
        _log("\n✓ All four RMS < 1%")
    else:
        _log("\n✗ One or more RMS >= 1%")

    # write log if requested
    lp = log_path if log_path else globals().get('log_result', None)
    if lp:
        d = os.path.dirname(lp)
        if d:
            os.makedirs(d, exist_ok=True)
        with open(lp, 'w', encoding='utf-8') as fh:
            fh.writelines(out_lines)

    # return mapping of final percentages
    return { name: float(v) for name, v in zip(coord_names, final_vals) }



def check_constraint(outdir: str, input_level_number: int = 0, log_path: str = None):
    """Check constraint file bssn_constraint.dat for given grid level.
    When input_level_number == 0, verify that Constraint_H, Constraint_Px,
    Constraint_Py and Constraint_Pz are always < 2. Write results to log_path if provided.
    """
    out_lines = []
    def _log(msg=""):
        s = str(msg)
        print(s)
        out_lines.append(s + ("\n" if not s.endswith("\n") else ""))

    file0 = os.path.join(outdir, "bssn_constraint.dat")
    _log("")
    _log(f"Checking constraints file: {file0}")

    data = numpy.loadtxt(file0)

    time          = data[:,0]
    Constraint_H  = data[:,1]
    Constraint_Px = data[:,2]
    Constraint_Py = data[:,3]
    Constraint_Pz = data[:,4]
    # following columns may exist but are not needed for this check

    # determine level_number and array shapes following plot_xiaoqu logic
    if (input_data.basic_grid_set == "Patch"):
        level_number = input_level_number
        length0 = input_data.grid_level
        length1 = len(time) // length0
    elif (input_data.basic_grid_set == "Shell-Patch"):
        level_number = input_level_number + 1
        length0 = input_data.grid_level + 1
        length1 = len(time) // length0
    else:
        # fallback: treat as single level
        level_number = input_level_number
        length0 = 1
        length1 = len(time)

    # allocate and fill arrays
    Constraint_H2  = numpy.zeros( (length0, length1) )
    Constraint_Px2 = numpy.zeros( (length0, length1) )
    Constraint_Py2 = numpy.zeros( (length0, length1) )
    Constraint_Pz2 = numpy.zeros( (length0, length1) )

    for i in range(length0):
        for j in range(length1):
            idx = j*length0 + i
            if idx < len(time):
                Constraint_H2[i,j]  = Constraint_H[ idx ]
                Constraint_Px2[i,j] = Constraint_Px[ idx ]
                Constraint_Py2[i,j] = Constraint_Py[ idx ]
                Constraint_Pz2[i,j] = Constraint_Pz[ idx ]

    # Only perform the requested check for input_level_number == 0
    if input_level_number == 0:
        _log("")
        _log(f"Performing threshold check for grid level index (internal) = {level_number}")

        H_vals  = Constraint_H2[level_number]
        Px_vals = Constraint_Px2[level_number]
        Py_vals = Constraint_Py2[level_number]
        Pz_vals = Constraint_Pz2[level_number]

        def _check_arr(name, arr, threshold=2.0):
            maxv = numpy.max(arr)
            ok = bool(numpy.all(arr < threshold))
            _log(f"  {name}: max = {maxv:.6e} -> {'OK' if ok else 'FAIL'} (threshold {threshold})")
            return ok

        ok_H  = _check_arr('Constraint_H',  H_vals)
        ok_Px = _check_arr('Constraint_Px', Px_vals)
        ok_Py = _check_arr('Constraint_Py', Py_vals)
        ok_Pz = _check_arr('Constraint_Pz', Pz_vals)

        if ok_H and ok_Px and ok_Py and ok_Pz:
            _log("\n✓ All checked constraints are below 2.0 for the specified level.")
        else:
            _log("\n✗ One or more constraints exceed or equal 2.0 for the specified level.")

    # write log if requested
    lp = log_path if log_path else globals().get('log_result', None)
    if lp:
        d = os.path.dirname(lp)
        if d:
            os.makedirs(d, exist_ok=True)
        with open(lp, 'w', encoding='utf-8') as fh:
            fh.writelines(out_lines)

    return


def plot_rms_time(actual_path: str, sample_path: str, out_png: str = None, max_points: int = 10000):
    """
    画四个坐标（p1_x, p1_y, p2_x, p2_y）的 RMS(百分比) 随时间变化曲线，
    RMS 在每个时间点处为从头到该时间点的累计 RMS（与 check_accuracy 的计算一致）。
    out_png: 若提供则保存图片到该路径；否则保存到当前目录下 'RMS_plot.png'。
    max_points: 绘图时最多采样点数（默认 500），自动下采样以加速绘图。
    """
    if plt is None:
        raise RuntimeError("matplotlib 未安装：pip3 install matplotlib")

    a = numpy.loadtxt(actual_path)
    s = numpy.loadtxt(sample_path)
    M = min(len(a), len(s))
    if M == 0:
        raise RuntimeError("没有可比较的行数")

    times = a[:M, 0]
    puncture_num = input_data.puncture_number
    coord_cols = puncture_num * 3
    if a.shape[1] < 1 + coord_cols or s.shape[1] < 1 + coord_cols:
        raise ValueError(f"Input files do not have enough columns (need >= {1 + coord_cols}).")

    actual_coords = a[:M, 1:1 + coord_cols]
    sample_coords = s[:M, 1:1 + coord_cols]

    # names 和需要计算的列索引（只取 x,y）
    coord_names = []
    col_indices = []
    for p in range(puncture_num):
        coord_names.append(f"p{p+1}_x")
        coord_names.append(f"p{p+1}_y")
        col_indices.append(3*p + 0)
        col_indices.append(3*p + 1)

    # 生成要绘制的采样索引，最多 max_points 个
    if M <= max_points:
        ks = list(range(1, M+1))
    else:
        step = max(1, M // max_points)
        ks = list(range(1, M+1, step))
        if ks[-1] != M:
            ks.append(M)

    rms_all = numpy.zeros((len(ks), len(col_indices)))
    times_plot = []

    eps = 1e-14
    for i, k in enumerate(ks):
        ac = actual_coords[:k]
        sc = sample_coords[:k]
        times_plot.append(float(times[k-1]))
        row = []
        for idx in col_indices:
            a_col = ac[:, idx]
            s_col = sc[:, idx]
            diff = numpy.abs(a_col - s_col)
            denom = numpy.maximum(a_col, s_col)
            denom[denom == 0] = eps
            frac = diff / denom
            rms_frac = numpy.sqrt(numpy.mean(frac**2))
            row.append(rms_frac * 100.0)
        rms_all[i, :] = numpy.array(row)

    # 绘图
    fig, ax = plt.subplots(figsize=(6, 5))
    styles = ['-', '--', '-.', ':']
    for j, name in enumerate(coord_names):
        style = styles[j % len(styles)]
        ax.plot(times_plot, rms_all[:, j], style, label=name, linewidth=1.2)

    ax.set_xlabel("time")
    ax.set_ylabel("RMS error (%)")
    ax.set_title("RMS error (percent) vs time for BH x/y coordinates")
    ax.grid(True, linestyle=':', alpha=0.6)
    ax.legend(loc='best', fontsize='small')
    ax.set_ylim(0.0, 4e-6)
    ax.annotate(
            "Competition Threshold: 1% (Far above chart)",
            xy=(0.5, 1.0), xycoords='axes fraction',
            xytext=(0.5, 1.08), textcoords='axes fraction',
            ha='center', va='bottom',
            color='red', fontsize=11, fontweight='bold',

        )
    if out_png is None:
        out_png = os.path.join(os.getcwd(), "RMS_plot.png")
    d = os.path.dirname(out_png)
    if d:
        os.makedirs(d, exist_ok=True)
    fig.tight_layout()
    fig.savefig(out_png, dpi=150, bbox_inches='tight')
    plt.close(fig)
    return out_png

Sample_directory = os.path.join("sample")
root_directory = os.path.join("GW150914")
binary_results_directory = os.path.join(root_directory,"AMSS_NCKU_output")
RMS_result = os.path.join(root_directory,"AMSS_NCKU_output/RMS.log")
constraint_result = os.path.join(root_directory,"AMSS_NCKU_output/Contraint.log")

check_accuracy(
    os.path.join(binary_results_directory, "bssn_BH.dat"),
    os.path.join(Sample_directory, "bssn_BH.dat"),
    # log_path=RMS_result
    )

check_constraint(
    binary_results_directory,
    input_level_number=0,
    # log_path=constraint_result
    )

png_path = os.path.join(binary_results_directory, "RMS_plot.png")
# 限制绘图点数以避免过大采样
png = plot_rms_time(
    os.path.join(binary_results_directory, "bssn_BH.dat"),
    os.path.join(Sample_directory, "bssn_BH.dat"),
    out_png=png_path
)
print(f"RMS 时间图已保存: {png}")