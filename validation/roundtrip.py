from pymongo import MongoClient
import xarray, numpy, random

client = MongoClient('mongodb://database/argo')
db = client.argo

while True:
    # pick a year, open the corresponding file and extract some dimensions
    year = random.choice(list(range(2013,2025)))
    print('running through random checks for', year)
    thetaNC = xarray.open_dataset('data/'+str(year)+'/Theta_bsoseI156_'+str(year)+'_5day.nc')
    saltNC  = xarray.open_dataset('data/'+str(year)+'/Salt_bsoseI156_'+str(year)+'_5day.nc')
    trac03NC  = xarray.open_dataset('data/'+str(year)+'/O2_bsoseI156_'+str(year)+'_5day.nc')
    longitudes = [float(x) for x in list(thetaNC.coords['XC'].values)]
    latitudes = [float(x) for x in list(thetaNC.coords['YC'].values)]
    levels = [float(x) for x in list(thetaNC.coords['Z'].values)]

    for iter in range(10000): # pick a year and stick with it for a bunch of pulls
        if iter%1000 == 0:
            print('iteration', iter)

        logmessage = ''

        # get a random profile, or pick one by ID
        p = list(db.bsose.aggregate([{"$sample": {"size": 1}}]))[0]
        #p = list(db.bsose.find({"_id":"xxx"}))[0]
        m = list(db.timeseriesMeta.find({"_id":p['metadata'][0]}))[0]
        logmessage += 'Checking profile id ' + str(p['_id']) + '\n'
        loglen = len(logmessage)

        # extract some metadata
        lat = p['geolocation']['coordinates'][1]
        lon = p['geolocation']['coordinates'][0]%360
        level = p['level']

        # find variable indexes
        try:
            theta_idx = p['data_info'][0].index('THETA')
        except ValueError:
            theta_idx = -1
        try:
            salt_idx = p['data_info'][0].index('SALT')
        except ValueError:
            salt_idx = -1
        try:
            trac03_idx = p['data_info'][0].index('TRAC03')
        except ValueError:
            trac03_idx = -1

        # extract variable vectors for the year in question
        if theta_idx > -1:
            theta = p['data'][theta_idx][(year-2013)*73:(year+1-2013)*73] # 2013 is the first model year, 73 timesteps per year
        else:
            theta = []
        if salt_idx > -1:
            salt = p['data'][salt_idx][(year-2013)*73:(year+1-2013)*73]
        else:
            salt = []
        if trac03_idx > -1:
            trac03 = p['data'][trac03_idx][(year-2013)*73:(year+1-2013)*73]
        else:
            trac03 = []

        # find this subset in the netcdf files
        lonidx = longitudes.index(lon)
        latidx = latitudes.index(lat)
        levelidx = levels.index(-1*level)

        # extract timeseries at these indexes
        theta_timeseries = list(thetaNC['THETA'][:,levelidx,latidx,lonidx].values)
        theta_timeseries = [float(x) for x in theta_timeseries]
        salt_timeseries = list(saltNC['SALT'][:,levelidx,latidx,lonidx].values)
        salt_timeseries = [float(x) for x in salt_timeseries]
        trac03_timeseries = list(trac03NC['TRAC03'][:,levelidx,latidx,lonidx].values)
        trac03_timeseries = [float(x) for x in trac03_timeseries]

        if not numpy.allclose(theta, theta_timeseries, equal_nan=True):
            logmessage += 'Theta mismatch\n'
            logmessage += 'Profile ID: ' + str(p['_id']) + '\n'
        if not numpy.allclose(salt, salt_timeseries, equal_nan=True):
            logmessage += 'Salt mismatch\n'
            logmessage += 'Profile ID: ' + str(p['_id']) + '\n'
        if not numpy.allclose(trac03, trac03_timeseries, equal_nan=True):
            logmessage += 'Trac03 mismatch\n'
            logmessage += 'Profile ID: ' + str(p['_id']) + '\n'

        for f in [thetaNC, saltNC, trac03NC]:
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


