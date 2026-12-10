"""
Functions retired from GRAPES2 modules on 2026-12-07: nothing called them.
Kept for reference only; this file is not imported and its imports are not
listed. Origin of each function is in the comment above it.
"""


# From modules/call.py
def calculate_mad_z_score(case_coverage, background_coverage_list):
    # cnv_case is the log2 ratio for the CNV in your case sample (a single value)
    # cnv_background is a list/array of log2 ratios for the CNV in your background samples

    median_background = np.median(background_coverage_list)
    mad_background = np.median(np.abs(background_coverage_list - median_background))
    mad_z_score = 0.6745 * (case_coverage - median_background) / mad_background

    return mad_z_score


# From modules/hmmnb.py
def update_state_dispersion(obs_dict, sample, chr, state_assignments, scale_factor=100, epsilon=1e-8):
    """
    For each state, compute a dispersion estimate by pooling the background
    parameters (bg_mean and bg_std) across exons assigned to that state.
    
    For each exon, we use a method‐of–moments estimator:
       alpha_i = max(((bg_std*scale_factor)^2 - (bg_mean*scale_factor)) / ((bg_mean*scale_factor)^2), epsilon)
    
    Then, for each state, return the median of the alpha_i values.
    """
    dispersions = {}
    n_states = max(state_assignments) + 1
    for s in range(n_states):
        estimates = []
        for region, state in zip(obs_dict[chr], state_assignments):
            if state == s:
                bg_mean = region[sample]["bg_mean"]
                bg_std = region[sample]["bg_std"]
                bg_mean_scaled = bg_mean * scale_factor
                bg_std_scaled = bg_std * scale_factor
                if bg_mean_scaled > epsilon:
                    alpha_i = (bg_std_scaled**2 - bg_mean_scaled) / (bg_mean_scaled**2)
                    alpha_i = max(alpha_i, epsilon)
                    estimates.append(alpha_i)
        if estimates:
            dispersions[s] = np.median(estimates)
        else:
            dispersions[s] = 0.01
    disp_array = np.zeros(n_states)
    for s in range(n_states):
        disp_array[s] = dispersions.get(s, 0.01)
    return disp_array


# From modules/hmmnb.py
def update_global_dispersion(obs_dict, sample, chr, scale_factor=100, epsilon=1e-8):
    """
    Compute a global dispersion parameter by pooling background estimates from all exons.
    
    For each exon, we estimate dispersion as:
         alpha_i = max( ( (bg_std*scale_factor)^2 - (bg_mean*scale_factor) ) / ((bg_mean*scale_factor)^2), epsilon )
    and then return the median of these estimates.
    """
    estimates = []
    min_alpha = 0.05
    
    for region in obs_dict[chr]:
        bg_mean = region[sample]["bg_mean"]
        bg_std = region[sample]["bg_std"]
        bg_mean_scaled = bg_mean * scale_factor
        bg_std_scaled = bg_std * scale_factor

        msg = f" INFO: bg_mean_scaled {bg_mean_scaled}"
        print(msg)

        if bg_mean_scaled > epsilon:
            alpha_i = abs((bg_std_scaled**2 - bg_mean_scaled) / (bg_mean_scaled**2))
            msg = f" INFO: alpha_i {alpha_i}"
            print(msg)
            alpha_i = max(alpha_i, epsilon)

            estimates.append(alpha_i)
    msg = f" INFO: before global_dispersion {np.median(estimates)}"
    print(msg)
    if estimates:
        median_estimates = np.median(estimates)
        return max(median_estimates, min_alpha)
    else:
        return min_alpha


# From modules/plot.py
def plot_svd_removal(df, png_file):

    plt.figure(figsize=(10, 10))
    sns.scatterplot(x='PC1', y='PC2', data=df)
    plt.title('First two Principal Components')
    plt.savefig(png_file, format='png', dpi=300)
    plt.close()


# From modules/readcount.py
def unify_read_depths(sample_list, analysis_dict):
    """ """
    df_list = []
    df_ready_bed = pd.read_csv(
        analysis_dict["ready_bed"],
        header=0,
        sep="\t",
        names=["chr", "start", "end", "region", "gc", "map"],
    )

    for sample in sample_list:
        df = pd.read_csv(
            sample.region_coverage,
            compression="gzip",
            header=0,
            sep="\t",
            names=["chr", "start", "end", "region", sample.name],
        )
        df["gc"] = df_ready_bed["gc"]
        df["map"] = df_ready_bed["map"]
        df = df[["chr", "start", "end", "region", "gc", "map", sample.name]]
        df_list.append(df)

    merge = partial(
        pd.merge, on=["chr", "start", "end", "region", "gc", "map"], how="outer"
    )
    merged_df = reduce(merge, df_list)
    merged_df = merged_df[(df["end"] - df["start"]) > 10]
    unified_depth_name = ("{}.region.read.depth.bed").format(
        analysis_dict["output_name"]
    )
    unified_raw_depth = str(Path(analysis_dict["output_dir"]) / unified_depth_name)
    merged_df.to_csv(unified_raw_depth, sep="\t", index=False)

    analysis_dict["unified_raw_depth"] = unified_raw_depth
    return analysis_dict


# From modules/readcount.py
def extract_read_depth_exome(sample_list, analysis_dict, ngs_utils_dict, ann_dict):
    """ """

    analysis_dict = annotate_gc(analysis_dict)

    analysis_dict = annotate_mappability(analysis_dict, ann_dict)

    all_coverage_files = []
    for sample in sample_list:

        # Mosdepth output files
        mosdepth_summary_name = ("{}{}").format(sample.name, ".mosdepth.summary.txt")
        mosdepth_region_name = ("{}{}").format(sample.name, ".regions.bed.gz")
        mosdepth_per_base_name = ("{}{}").format(sample.name, ".per-base.bed.gz")

        # ROI mean coverage
        sample_region_file = Path(sample.sample_folder) / mosdepth_region_name

        # Per base coverage
        sample_per_base_file = Path(sample.sample_folder) / mosdepth_per_base_name

        sample.add("region_coverage", sample_region_file)
        sample.add("base_coverage", sample_per_base_file)

        mosdepth_output = str(Path(sample.sample_folder) / sample.name)

        cmd = ("{} --fast-mode --by {} {} {}").format(
            ngs_utils_dict["mosdepth"],
            analysis_dict["ready_bed"],
            mosdepth_output,
            sample.bam,
        )

        if not os.path.isfile(sample_per_base_file):
            msg = f" INFO: Extracting coverage from sample {sample.name}"
            logging.info(msg)
            p1 = subprocess.run(
                cmd, shell=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE
            )
            output = p1.stdout.decode("UTF-8")
            error = p1.stderr.decode("UTF-8")
            total_reads = ""
            if not error:
                msg = " INFO: Coverage extraction ended successfully"
                logging.info(msg)
            else:
                if re.search("error", error):
                    msg = f" INFO: {error.strip()}"
                    logging.error(msg)
                    msg = " INFO: Could not extract coverage"
                    logging.error(msg)
                else:
                    tmp = error.split("\n")
                    for line in tmp:
                        if line.startswith("Read"):
                            m = re.search(r"\d+", line)
                            total_reads = m.group()
        else:
            msg = (" INFO: Skipping coverage extraction from sample {}").format(
                sample.name
            )
            logging.info(msg)

    analysis_dict = unify_read_depths(sample_list, analysis_dict)
    return sample_list, analysis_dict
