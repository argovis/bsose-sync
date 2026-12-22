from pymongo import MongoClient
import xarray, numpy, random

client = MongoClient('mongodb://database/argo')
db = client.argo

# upstream files, one per data variable, each holding every timestep.
# add an entry here for each variable once it has been loaded.
files = {
    'THETA': 'data/Theta_bgoseI042_2013to2025_monthly.nc',
}
steps_per_year = 12 # monthly
first_year = 2013   # first model year
last_year = 2025

upstream = {}
for variable in files:
    upstream[variable] = xarray.open_dataset(files[variable])

# all files share the same grid; read it from any one of them
anyfile = list(upstream.values())[0]
longitudes = [float(x) for x in list(anyfile.coords['XC'].values)]
latitudes = [float(x) for x in list(anyfile.coords['YC'].values)]
levels = [float(x) for x in list(anyfile.coords['Z'].values)]

while True:
    # pick a year to check; that year must already be loaded for every variable in `files`
    year = random.choice(list(range(first_year,last_year+1)))
    print('running through random checks for', year)
    first_step = (year-first_year)*steps_per_year
    last_step = (year+1-first_year)*steps_per_year

    for iter in range(10000): # pick a year and stick with it for a bunch of pulls
        if iter%1000 == 0:
            print('iteration', iter)

        logmessage = ''

        # get a random profile, or pick one by ID
        p = list(db.bgose.aggregate([{"$sample": {"size": 1}}]))[0]
        #p = list(db.bgose.find({"_id":"xxx"}))[0]
        m = list(db.timeseriesMeta.find({"_id":p['metadata'][0]}))[0]
        logmessage += 'Checking profile id ' + str(p['_id']) + '\n'
        loglen = len(logmessage)

        # extract some metadata
        lat = p['geolocation']['coordinates'][1]
        lon = p['geolocation']['coordinates'][0]%360
        level = p['level']

        # find this point in the netcdf files
        lonidx = longitudes.index(lon)
        latidx = latitudes.index(lat)
        levelidx = levels.index(-1*level)

        for variable in files:
            # this year's values from the mongodb document, if it has this variable at all
            if variable in p['data_info'][0]:
                variable_idx = p['data_info'][0].index(variable)
                from_mongo = p['data'][variable_idx][first_step:last_step]
            else:
                from_mongo = []

            # the same year at the same point in the upstream file
            from_file = list(upstream[variable][variable][first_step:last_step,levelidx,latidx,lonidx].values)
            from_file = [float(x) for x in from_file]

            if len(from_mongo) != len(from_file) or not numpy.allclose(from_mongo, from_file, equal_nan=True):
                logmessage += variable + ' mismatch\n'
                logmessage += 'Profile ID: ' + str(p['_id']) + '\n'

        for f in upstream.values():
            # check metadata doc against all upstream files - assumed some things are a function only of lon,lat, recorded only once

            if f['rA'].values[latidx,lonidx] != m['cell_area']:
                logmessage += 'Cell area mismatch with file ' + f.encoding.get('source') + '\n'
                logmessage += 'Profile ID: ' + str(p['_id']) + '\n'

            if f['Depth'].values[latidx,lonidx] != m['ocean_depth']:
                logmessage += 'ocean_depth mismatch with file ' + f.encoding.get('source') + '\n'
                logmessage += 'Profile ID: ' + str(p['_id']) + '\n'

            if f['maskInC'].values[latidx,lonidx] != m['interior_2d_mask']:
                logmessage += 'interior_2d_mask mismatch with file ' + f.encoding.get('source') + '\n'
                logmessage += 'Profile ID: ' + str(p['_id']) + '\n'

            if f['rSurfC'].values[latidx, lonidx] != m['depth_r0_to_ref_surface']:
                logmessage += 'depth_r0_to_ref_surface mismatch with file ' + f.encoding.get('source') + '\n'
                logmessage += 'Profile ID: ' + str(p['_id']) + '\n'

            if f['rLowC'].values[latidx, lonidx] != m['depth_r0_to_bottom']:
                logmessage += 'depth_r0_to_bottom mismatch with file ' + f.encoding.get('source') + '\n'
                logmessage += 'Profile ID: ' + str(p['_id']) + '\n'

            # same idea for data doc
            if f['drF'].values[levelidx] != p['cell_z_size']:
                logmessage += 'cell_z_size mismatch with file ' + f.encoding.get('source') + '\n'
                logmessage += 'Profile ID: ' + str(p['_id']) + '\n'

            if f['hFacC'].values[levelidx,latidx,lonidx] != p['cell_vertical_fraction']:
                logmessage += 'cell_vertical_fraction mismatch with file ' + f.encoding.get('source') + '\n'
                logmessage += 'Profile ID: ' + str(p['_id']) + '\n'

            if f['maskC'].values[levelidx,latidx,lonidx] != p['sea_binary_mask_at_t_locaiton']:
                logmessage += 'sea_binary_mask_at_t_locaiton mismatch with file ' + f.encoding.get('source') + '\n'
                logmessage += 'Profile ID: ' + str(p['_id']) + '\n'

            if f['rhoRef'].values[levelidx] != p['reference_density_profile']:
                logmessage += 'reference_density_profile mismatch with file ' + f.encoding.get('source') + '\n'
                logmessage += 'Profile ID: ' + str(p['_id']) + '\n'

        if len(logmessage) > loglen:
            print(logmessage)


