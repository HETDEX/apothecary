import numpy as np
import glob
import os
from astropy.table import Table
from tqdm import tqdm
import tables

# import matplotlib.pyplot as plt
# %matplotlib inline

dex_avg_tput = 0.12
dex_avg_time = 1080.0 #s

dates = np.loadtxt("moon_illumination_McDonald_0100CDT_2024-08-01_to_2024-09-30.tsv",usecols=[0],dtype=int,unpack=True,skiprows=1)
pct_full = np.loadtxt("moon_illumination_McDonald_0100CDT_2024-08-01_to_2024-09-30.tsv",usecols=[1],dtype=float,unpack=True,skiprows=1)
Moon = Table([dates,pct_full],names=["date","full"])

print("main shot table ...")
fns = sorted(glob.glob("/scratch/03261/polonius/parallel/m20240?/sci*/summary.txt"))

#iterate over all the summary.txt files and find the sky and exp time

list_date = []
list_shotid = []
list_tot_time = []
list_dust = []
list_resp4500 = []
list_fwhm = []
list_sky = []
list_bad_amps = []
list_line_dets = []
list_moon = []

for fn in tqdm(fns):
    date = int(os.path.dirname(fn).split("/sci")[1].split("v")[0])
    shotid = int(os.path.dirname(fn).split("/sci")[1].split("/")[0].replace("v", ""))
    tot_time = 0.0
    dust = 0.0
    resp4500 = 0.0
    fwhm = 0.0
    sky = 0.0
    bad_amps = 0.0
    line_dets = 0
    moon = Moon["full"][Moon['date'] == date][0]
    with open(fn) as f:
        for line in f:
            if "exptimes:" in line:
                if "total" in line:
                    tot_time = float(line.split()[1].replace("s", ""))
                else:
                    toks = line.replace("[", "").replace("]", "").split()
                    tot_time = np.sum([float(t) for t in toks[1:]])
                # print(date, tot_time)
            elif "dust_corr@4540" in line:
                if "???" not in line:
                    dust = float(line.split()[1].replace("x", ""))
            elif "response_4540" in line:
                if "???" not in line:
                    resp4500 = float(line.split()[1])
            elif "fwhm_virus" in line:
                if "???" not in line:
                    fwhm = float(line.split()[1])
            elif "Avg sky:" in line:
                if "???" not in line:
                    sky = float(line.split()[2])
            elif "Bad Amps:" in line:
                if "???" not in line:
                    # bad_amps = float(line.split()[2])/float(line.splot()[3])
                    bad_amps = float(line.split()[2].split("/")[0]) / float(line.split()[2].split("/")[1])
            elif "Line Dets:" in line:
                if "???" not in line:
                    line_dets = int(line.split()[2])

    list_date.append(date)
    list_shotid.append(shotid)
    list_tot_time.append(tot_time)
    list_dust.append(dust)
    list_resp4500.append(resp4500)
    list_fwhm.append(fwhm)
    list_sky.append(sky)
    list_bad_amps.append(bad_amps)
    list_line_dets.append(line_dets)
    list_moon.append(moon)

T = Table([list_shotid, list_tot_time, list_dust, list_resp4500, list_fwhm, list_sky, list_bad_amps, list_line_dets,
           list_moon],
          names=["shotid", "tot_time", "dust", "resp4500", "fwhm", "sky", "bad_amps", "line_dets", "moon"])


T.write("shots_m202408.fits",format="fits",overwrite=True)

#different estimate of counts
print("empty fibers ...")
fns = sorted(glob.glob("/scratch/03261/polonius/parallel/m20240?/sci*/empty_fibers_*ff.fits"))

T['avg_trim_fluxd'] = [0.0]
for fn in tqdm(fns):
    try:
        shotid = int(os.path.dirname(fn).split("/sci")[1].split("/")[0].replace("v", ""))
        t = Table.read(fn, format="fits")
        sel = T['shotid'] == shotid
        fluxd = np.nanmedian(t['trim_fluxd'][0, 265:516])  # 4000-4500 AA
        contrib = np.nanmedian(t['trim_contrib'][0, 265:516])  # 4000-4500 AA
        # raw_fluxd
        # fluxd = np.nanmedian(t['raw_fluxd'][0,265:516]) #4000-4500 AA
        # contrib  = np.nanmedian(t['raw_contrib'][0,265:516]) #4000-4500 AA

        # print(contrib, fluxd)
        if fluxd is not None and fluxd > 0 and contrib is not None and contrib > 1000:
            T['avg_trim_fluxd'][sel] = fluxd
    except:
        print(f"Failure: {fn}")

T.write("shots_m202408.fits",format="fits",overwrite=True)

#different estimate of counts
#yet another way
print("fiber averages ...")
fns = sorted(glob.glob("/scratch/03261/polonius/parallel/m20240?/sci*/2024*v???.h5"))
T['mn_calfib_counts'] = [-9999.9]
T['md_calfib_counts'] = [-9999.9]
T['mn_calfibe_counts'] = [-9999.9]
T['md_calfibe_counts'] = [-9999.9]
T['mn_sky_subtracted'] = [-9999.9]
T['md_sky_subtracted'] = [-9999.9]

for fn in tqdm(fns):
    try:
        shotid = int(os.path.dirname(fn).split("/sci")[1].split("/")[0].replace("v", ""))
        sel = T['shotid'] == shotid

        h5 = tables.open_file(fn)
        calfib_counts = h5.root.Data.Fibers.read(field="calfib_counts")
        calfibe_counts = h5.root.Data.Fibers.read(field="calfibe_counts")
        sky_subtracted = h5.root.Data.Fibers.read(field="sky_subtracted")
        h5.close()

        T['mn_calfib_counts'][sel] = np.nanmean(np.nanmean(calfib_counts, axis=0)[265:765])
        T['md_calfib_counts'][sel] = np.nanmean(np.nanmedian(calfib_counts, axis=0)[265:765])
        T['mn_calfibe_counts'][sel] = np.nanmean(np.nanmean(calfibe_counts,axis=0)[265:765])
        T['md_calfibe_counts'][sel] = np.nanmean(np.nanmedian(calfibe_counts,axis=0)[265:765])
        # these are 1032, so this is not exactly the same, but close
        T['mn_sky_subtracted'][sel] = np.nanmean(np.nanmean(sky_subtracted,axis=0)[265:765])
        T['md_sky_subtracted'][sel] = np.nanmean(np.nanmedian(sky_subtracted,axis=0)[265:765])
    except:
        print(f"Failure: {fn}")


T.write("shots_m202408.fits",format="fits",overwrite=True)

print("Done.")