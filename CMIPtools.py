# author: Arthur Prigent
# email: arthur.prigent@univ-brest.fr

# 24/11/2026

###############################################################
import Atools as Atools
from load_librairies import *

###############################################################
# TO UPDATE WITH YOUR DIRECTORY                               
###############################################################
dir_cmip7 = '/data0/user/aprigent/CMIP7/TAV_Data/'
dir_cmip7_picontrol = dir_cmip7+'/picontrol/tos_mon_tavg-u-hxy-sea/'
dir_cmip7_hist = dir_cmip7+'historical/tos_mon_tavg-u-hxy-sea/'
###############################################################
###############################################################


def nandetrend(y):
    ''' Remove the linear trend from the data '''
    
    x = np.arange(0,y.shape[0],1)
    m, b, r_val, p_val, std_err = stats.linregress(x,np.array(y))
    y_detrended= np.array(y) - m*x -b
    y_detrended = y_detrended + np.mean(y)
    return y_detrended


###############################################################
def load_cmip7_tos_member(filename):

    ds = xr.open_dataset(filename)

    # Works with both datetime64 and cftime/object time coordinates
    try:
        ds = ds.sel(time=slice("1982-01-01", "2021-12-31"))
    except ValueError:
        ds = ds.sel(time=slice('1982-01-01', '2021-12-30'))

    # Detrend each grid point
    ydata = np.array(ds.tos)

    sst_detrend = np.full_like(ydata, np.nan)

    for j in range(ydata.shape[1]):
        for k in range(ydata.shape[2]):
            sst_detrend[:, j, k] = nandetrend(ydata[:, j, k])

    sst_detrended = xr.DataArray(
        sst_detrend,
        dims=ds.tos.dims,
        coords=ds.tos.coords,
        name="sst"
    )

    # Anomalies / normalization
    ssta_detrended, _ = Atools.ano_norm_t(sst_detrended)

    return xr.Dataset({
        "sst": sst_detrended,
        "ssta": ssta_detrended
    })


###############################################################



def load_cmip7_model(model):

    pattern = os.path.join(
        dir_cmip7_hist,
        f"tos_historical_{model}_r*i1p1f*_g*.nc"
    )

    files = sorted(glob.glob(pattern))

    print(f"{model}: found {len(files)} ensemble members")

    members = []

    for filename in files:

        # Extract ensemble member from filename
        member = int(
            os.path.basename(filename)
            .split("_r")[1]
            .split("i")[0]
        )

        print(f"  loading member r{member}")

        ds_member = load_cmip7_tos_member(filename)

        # Add ensemble member dimension
        ds_member = ds_member.expand_dims(member=[member])

        members.append(ds_member)

    # Concatenate all ensemble members
    ds_model = xr.concat(
        members,
        dim="member"
    )

    return ds_model


###############################################################
###############################################################
def load_cmip7_tos_piControl(model):

    filename = glob.glob(
        dir_cmip7_picontrol +
        f"tos_piControl_{model}_*.nc"
    )

    # There should be exactly one piControl file
    if len(filename) != 1:
        raise FileNotFoundError(
            f"Expected exactly one piControl file for {model}, "
            f"found {len(filename)}:\n{filename}"
        )

    filename = filename[0]

    ds = xr.open_dataset(filename)

    # ---------------------------------------------------------
    # Keep only the last 50 years of the piControl run
    # ---------------------------------------------------------
    years = ds.time.dt.year.values

    end_year = years[-1]
    start_year = end_year - 49

    ds = ds.isel(
        time=(years >= start_year) & (years <= end_year)
    )

    # ---------------------------------------------------------
    # Detrend each grid point
    # ---------------------------------------------------------
    ydata = np.array(ds.tos)

    sst_detrend = np.full_like(ydata, np.nan)

    for j in range(ydata.shape[1]):
        for k in range(ydata.shape[2]):
            sst_detrend[:, j, k] = nandetrend(ydata[:, j, k])

    sst_detrended = xr.DataArray(
        sst_detrend,
        dims=ds.tos.dims,
        coords=ds.tos.coords,
        name="sst"
    )

    # ---------------------------------------------------------
    # Anomalies / normalization
    # ---------------------------------------------------------
    ssta_detrended, _ = Atools.ano_norm_t(sst_detrended)

    return xr.Dataset({
        "sst": sst_detrended,
        "ssta": ssta_detrended
    })


##############################################################################################################################
dir_cmip6_picontrol = "/data0/user/aprigent/CMIP7/TAV_Data/cmip6_picontrol/tos_mon_Omon/"


def load_cmip6_tos_piControl(model):

    # CMIP6 filenames look like: tos_Omon_<model>_piControl_<member>_<grid>_<time>.nc
    # The underscores around {model} avoid matching e.g. CESM2 vs CESM2-WACCM.
    filename = glob.glob(
        os.path.join(dir_cmip6_picontrol, f"tos_piControl_{model}_r1i1*.nc")
    )

    # There should be exactly one piControl file
    if len(filename) != 1:
        raise FileNotFoundError(
            f"Expected exactly one piControl file for {model}, "
            f"found {len(filename)}:\n{filename}"
        )

    filename = filename[0]

    ds = xr.open_dataset(filename)

    # ---------------------------------------------------------
    # Keep only the last 50 years of the piControl run
    # ---------------------------------------------------------
    years = ds.time.dt.year.values

    end_year = years[-1]
    start_year = end_year - 49

    ds = ds.isel(
        time=(years >= start_year) & (years <= end_year)
    )

    # ---------------------------------------------------------
    # Detrend each grid point
    # ---------------------------------------------------------
    ydata = np.array(ds.tos)

    sst_detrend = np.full_like(ydata, np.nan)

    for j in range(ydata.shape[1]):
        for k in range(ydata.shape[2]):
            sst_detrend[:, j, k] = nandetrend(ydata[:, j, k])

    sst_detrended = xr.DataArray(
        sst_detrend,
        dims=ds.tos.dims,
        coords=ds.tos.coords,
        name="sst"
    )

    # ---------------------------------------------------------
    # Anomalies / normalization
    # ---------------------------------------------------------
    ssta_detrended, _ = Atools.ano_norm_t(sst_detrended)

    return xr.Dataset({
        "sst": sst_detrended,
        "ssta": ssta_detrended
    })




###############################################################
def get_timeseries(ds):

    ssta = ds.ssta
    sst = ds.sst

    ssta_atl3 = Atools.data_sub(ssta, -20, 0, -3, 3)

    ssta_atl3_mean = (
        ssta_atl3
        .weighted(np.cos(np.deg2rad(ssta_atl3.lat)))
        .mean(("lon", "lat"))
    )

    ssta_aba = Atools.data_sub(ssta, 8, 16, -20, -10)

    ssta_aba_mean = (
        ssta_aba
        .weighted(np.cos(np.deg2rad(ssta_aba.lat)))
        .mean(("lon", "lat"))
    )

    sst_atl3 = Atools.data_sub(sst, -20, 0, -3, 3)

    sst_atl3_mean = (
        sst_atl3
        .weighted(np.cos(np.deg2rad(sst_atl3.lat)))
        .mean(("lon", "lat"))
    )

    sst_aba = Atools.data_sub(sst, 8, 16, -20, -10)

    sst_aba_mean = (
        sst_aba
        .weighted(np.cos(np.deg2rad(sst_aba.lat)))
        .mean(("lon", "lat"))
    )

    return (
        ssta_atl3_mean,
        ssta_aba_mean,
        sst_atl3_mean,
        sst_aba_mean
    )

###############################################################

def get_timeseries_oisst(ds):

    ssta = ds.ssta
    sst = ds.sst

    ssta_atl3 = Atools.data_sub(ssta, -20, 0, -3, 3)

    ssta_atl3_mean = (
        ssta_atl3
        .weighted(np.cos(np.deg2rad(ssta_atl3.lat)))
        .mean(("lon", "lat"))
    )

    ssta_aba = Atools.data_sub(ssta, 8, 16, -20, -10)

    ssta_aba_mean = (
        ssta_aba
        .weighted(np.cos(np.deg2rad(ssta_aba.lat)))
        .mean(("lon", "lat"))
    )

    sst_atl3 = Atools.data_sub(sst, -20, 0, -3, 3)

    sst_atl3_mean = (
        sst_atl3
        .weighted(np.cos(np.deg2rad(sst_atl3.lat)))
        .mean(("lon", "lat"))
    )

    sst_aba = Atools.data_sub(sst, 8, 16, -20, -10)

    sst_aba_mean = (
        sst_aba
        .weighted(np.cos(np.deg2rad(sst_aba.lat)))
        .mean(("lon", "lat"))
    )

    return (
        ssta_atl3_mean,
        ssta_aba_mean,
        sst_atl3_mean,
        sst_aba_mean
    )

###############################################################
def remap_seasonal_cycle_cmip(data):

    data_remap = np.ones((14))*np.nan


    data_remap[0] = data.values[-1]
    data_remap[1:-1] = data.values[:]
    data_remap[-1]= data.values[0]
    
    return data_remap

###############################################################
def get_seasonal_cycle(ssta_atl3, ssta_aba, sst_atl3, sst_aba,
                       member=1):

    # Monthly climatologies
    std_ssta_atl3 = ssta_atl3.groupby('time.month').std('time')
    std_ssta_aba = ssta_aba.groupby('time.month').std('time')

    sst_atl3_seasonal = sst_atl3.groupby('time.month').mean('time')
    sst_aba_seasonal = sst_aba.groupby('time.month').mean('time')

    # Select ensemble member
    std_ssta_atl3 = std_ssta_atl3.sel(member=member)
    std_ssta_aba = std_ssta_aba.sel(member=member)

    sst_atl3_seasonal = sst_atl3_seasonal.sel(member=member)
    sst_aba_seasonal = sst_aba_seasonal.sel(member=member)

    # Remapping
    sst_atl3_remap = remap_seasonal_cycle_cmip(sst_atl3_seasonal)
    sst_aba_remap = remap_seasonal_cycle_cmip(sst_aba_seasonal)

    std_ssta_atl3_remap = remap_seasonal_cycle_cmip(std_ssta_atl3)
    std_ssta_aba_remap = remap_seasonal_cycle_cmip(std_ssta_aba)

    # Return everything in a Dataset
    ds_seasonal = xr.Dataset({
        'sst_atl3': sst_atl3_seasonal,
        'sst_aba': sst_aba_seasonal,
        'std_ssta_atl3': std_ssta_atl3,
        'std_ssta_aba': std_ssta_aba,

        'sst_atl3_remap': sst_atl3_remap,
        'sst_aba_remap': sst_aba_remap,
        'std_ssta_atl3_remap': std_ssta_atl3_remap,
        'std_ssta_aba_remap': std_ssta_aba_remap,
    })

    return ds_seasonal
###############################################################
def get_seasonal_cycle_pi(ssta_atl3, ssta_aba, sst_atl3, sst_aba):

    # Monthly climatologies
    std_ssta_atl3 = ssta_atl3.groupby('time.month').std('time')
    std_ssta_aba = ssta_aba.groupby('time.month').std('time')

    sst_atl3_seasonal = sst_atl3.groupby('time.month').mean('time')
    sst_aba_seasonal = sst_aba.groupby('time.month').mean('time')



    # Remapping
    sst_atl3_remap = remap_seasonal_cycle_cmip(sst_atl3_seasonal)
    sst_aba_remap = remap_seasonal_cycle_cmip(sst_aba_seasonal)

    std_ssta_atl3_remap = remap_seasonal_cycle_cmip(std_ssta_atl3)
    std_ssta_aba_remap = remap_seasonal_cycle_cmip(std_ssta_aba)

    # Return everything in a Dataset
    ds_seasonal = xr.Dataset({
        'sst_atl3': sst_atl3_seasonal,
        'sst_aba': sst_aba_seasonal,
        'std_ssta_atl3': std_ssta_atl3,
        'std_ssta_aba': std_ssta_aba,

        'sst_atl3_remap': sst_atl3_remap,
        'sst_aba_remap': sst_aba_remap,
        'std_ssta_atl3_remap': std_ssta_atl3_remap,
        'std_ssta_aba_remap': std_ssta_aba_remap,
    })

    return ds_seasonal

###############################################################

def get_seasonal_cycle_oisst(ssta_atl3, ssta_aba, sst_atl3, sst_aba):

    # Monthly climatologies
    std_ssta_atl3 = ssta_atl3.groupby('time.month').std('time')
    std_ssta_aba = ssta_aba.groupby('time.month').std('time')

    sst_atl3_seasonal = sst_atl3.groupby('time.month').mean('time')
    sst_aba_seasonal = sst_aba.groupby('time.month').mean('time')


    # Remapping
    sst_atl3_remap = remap_seasonal_cycle_cmip(sst_atl3_seasonal)
    sst_aba_remap = remap_seasonal_cycle_cmip(sst_aba_seasonal)

    std_ssta_atl3_remap = remap_seasonal_cycle_cmip(std_ssta_atl3)
    std_ssta_aba_remap = remap_seasonal_cycle_cmip(std_ssta_aba)

    # Return everything in a Dataset
    ds_seasonal = xr.Dataset({
        'sst_atl3': sst_atl3_seasonal,
        'sst_aba': sst_aba_seasonal,
        'std_ssta_atl3': std_ssta_atl3,
        'std_ssta_aba': std_ssta_aba,

        'sst_atl3_remap': sst_atl3_remap,
        'sst_aba_remap': sst_aba_remap,
        'std_ssta_atl3_remap': std_ssta_atl3_remap,
        'std_ssta_aba_remap': std_ssta_aba_remap,
    })

    return ds_seasonal



###############################################################