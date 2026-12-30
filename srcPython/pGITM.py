#!/usr/bin/env python3
'''
Handle all unconcatenated output fragments 
produced during a GITM simulation.

This script works robustly and securely on a range of
unix-like environments with Python available
(i.e., any modern computer.)

GITM has three output backends; this script post-processes the two that
write a .header (the backend used is recorded there):
  legacy  - Per-block unformatted sequential files (.bNNNN) with an ASCII
            .header; blocks are merged and converted to a single .bin file
  mpiio   - A single .bin file (no record markers) with blocks at fixed
             offsets, plus a .header. The blocks are merged and rewritten 
             as .bin (identical to using "legacy" after processing)
  netcdf  - Output is written directly as a complete .nc file; no .header
             is written and no post-processing is needed.
'''

import os
from glob import glob
from subprocess import run
import argparse
import csv
import re
import datetime
import numpy as np
from multiprocessing import Pool

from scipy.io import FortranFile
from struct import unpack

# check if netcdf can be imported. if not, don't error unless writing netcdf files
canWriteCDF = True
try:
    from netCDF4 import Dataset
    from pyitm.fileio import variables
except:
    canWriteCDF = False

# This should work on most systems:
endChar='<'

# ----------------------------------------------------------------------------
# 
# ----------------------------------------------------------------------------

def get_args_pgitm():
    parser = argparse.ArgumentParser(
        description = "Post-process GITM model results."
        " (note: NetCDF functionality is only available through post_process.py)")
    parser.add_argument('-v',  \
                        action='store_true', default = False, \
                        help = 'set verbose to true')
    parser.add_argument('-norm',  \
                        action='store_true', default = False, \
                        help = 'DO NOT REMOVE processed files')
    parser.add_argument('-dir',
                        default = 'UA/data',
                        help = 'Directory to find unprocessed files')
    parser.add_argument('-header',
                        default = 'none',
                        help = 'Can process just one file if we want')
    args = parser.parse_args()

    return args

# ----------------------------------------------------------------------------
# 
# ----------------------------------------------------------------------------

def reverse_array(dataIn):
    nLons, nLats, nAlts = np.shape(dataIn)
    dataOut = np.zeros((nAlts, nLats, nLons))
    for iLat in range(nLats):
        for iLon in range(nLons):
            dataOut[:, iLat, iLon] = dataIn[iLon, iLat, :]
    return dataOut

# ----------------------------------------------------------------------------
# 
# ----------------------------------------------------------------------------

def write_gitm_file(file, data, doReverse = False, isVerbose = False):

    if (isVerbose):
        print(' -> Writing Fortran Binary file : ', file)
    fp = FortranFile(file, 'w')

    val = np.array([data["version"]], dtype = np.float64)
    fp.write_record(val)
    iVals = [data["nLonsTotal"], data["nLatsTotal"], data["nAltsTotal"]]
    fp.write_record(np.array(iVals, dtype = np.int32))

    # Write out variables!
    val = np.array([data["nVars"]], dtype = np.int32)
    fp.write_record(val)
    for var in data["vars"]:
        varpad = var.ljust(40).encode('utf-8')
        fp.write_record(varpad)

    # Write out time:
    ymdhmsm = np.array([data["time"].year, \
                        data["time"].month, \
                        data["time"].day, \
                        data["time"].hour, \
                        data["time"].minute, \
                        data["time"].second, \
                        int(data["time"].microsecond/1000.0)], \
                      dtype=np.int32)
    fp.write_record(ymdhmsm)

    for iVar in np.arange(data["nVars"]):
        v = data["vars"][iVar]
        if (doReverse):
            singleVarData = reverse_array(data[v])
        else:
            singleVarData = data[v]
        vals = np.array(singleVarData, dtype = np.float64)
        fp.write_record(vals)
    
    fp.close()
    

def _resolve_varname(oldName):
    """
    Common method for resolving a NetCDF shortname from what GITM wrote.

    Also resolves the name conflict between the 1D mlon/mlat dimension
    and the (3/4)-D variables.
    """

    newName = variables.get_short_names([oldName])[0]
    newName = newName.replace('[', '').replace(']', '')
    if 'mlon' in oldName:
        newName = 'MagLon'
    if 'mlat' in oldName:
        newName='MagLat'

    return newName

def _to_degrees(arr, rad_max):
    """Convert arr from radians to degrees if its values look like radians.

    Thresholds: radian lon spans at most ~2*pi + ghost (~7); radian lat
    ~pi/2 + ghost (~2); degree grids reach ~360 / ~90.
    """
    return np.rad2deg(arr) if np.nanmax(np.abs(arr)) <= rad_max else arr


def geo_to_degrees(data):
    """Put geographic lon/lat in data into degrees, in place.

    The .bin files hold geographic lon/lat in radians; netCDF holds degrees.
    Longitude/Latitude are the grid of geographic types; GeoLon/GeoLat are
    data variables on the magnetic grid of 2DMEL. Magnetic mlon/mlat are
    already degrees. Every record goes through here, whether it creates
    the file or is appended to it.
    """
    for name, rad_max in (('Longitude', 8.0), ('Latitude', 3.5),
                          ('GeoLon', 8.0), ('GeoLat', 3.5)):
        if name in data:
            data[name] = _to_degrees(data[name], rad_max)


_SCHEMA_CACHE = {}

def read_output_schema(dataDir):
    """Read the run's output_schema.csv from data/.

    File contains each variable as GITM names it with (its units and long
    name, as the netCDF backend writes them) for every output type.

    Returns a dict {(type, gitm_name): (units, long_name)}, empty if the
    file is not there (e.g. runs made before the schema existed).
    """
    path = os.path.join(dataDir, 'output_schema.csv')
    if path not in _SCHEMA_CACHE:
        schema = {}
        if os.path.exists(path):
            with open(path, newline='') as fh:
                rows = csv.reader(line for line in fh
                                  if not line.startswith('#'))
                for row in rows:
                    if len(row) < 4 or row[0] == 'type':
                        continue
                    schema[(row[0], row[1])] = (row[2], row[3])
        _SCHEMA_CACHE[path] = schema
    return _SCHEMA_CACHE[path]


# Geographic lon/lat are radians in .bin and in output_schema.csv;
# geo_to_degrees converts them, so their units are always these.
_DEGREE_UNITS = {'Longitude': 'degrees_east', 'GeoLon': 'degrees_east',
                 'Latitude': 'degrees_north', 'GeoLat': 'degrees_north'}
# Without a schema, PyITM's units are used, except these (PyITM says km for
# altitude; GITM writes metres).
_FALLBACK_UNITS = dict(_DEGREE_UNITS, Altitude='m')

def variable_attributes(data, varname):
    """Return (units, long_name) for one variable.

    Taken from output_schema.csv, so binary matches the native netCDF backend.
    For a variable the schema lacks (or with no schema), fall back to PyITM's table.
    """
    gitmName = data.get('gitm_names', {}).get(varname, varname)
    key = (data.get('outputType'), gitmName)
    schema = data.get('schema', {})
    if key in schema:
        units, longName = schema[key]
        return _DEGREE_UNITS.get(varname, units), longName

    longName = variables.get_long_names([varname])[0]
    getUnit = getattr(variables, 'get_unit', None)
    if getUnit is not None:
        pyitmUnit = getUnit(varname)
        suffix = ' (' + pyitmUnit + ')'
        if pyitmUnit and longName.endswith(suffix):
            longName = longName[:-len(suffix)]
    else:
        # Older PyITM has no get_unit; its long names end in "(unit)".
        pyitmUnit = ''
        m = re.match(r'^(.*\S)\s*\(([^()]*)\)$', longName)
        if m and longName != varname:
            longName, pyitmUnit = m.group(1), m.group(2)
    return _FALLBACK_UNITS.get(varname, pyitmUnit), longName


def create_netcdf(filename, data, isVerbose=False):

    if isVerbose:
        print(" --> Creating netCDF file:", filename)
    
    # Grid shape from the header (computed in process_one_file).
    # Magnetic-grid (2DMEL) files have no Longitude variable. Their axes are mlon/mlat.
    nz = data['nAltsTotal']
    ny = data['nLatsTotal']
    nx = data['nLonsTotal']

    # Set the names for Geo & Mag grids' dimensions
    if 'Longitude' in data:
        xname, yname = 'lon', 'lat'
        xsrc, ysrc = 'Longitude', 'Latitude'
        xlong, ylong = 'Longitude', 'Latitude'
        xunits, yunits = 'degrees_east', 'degrees_north'
    elif 'mlon' in data:
        xname, yname = 'mlon', 'mlat'
        xsrc, ysrc = 'mlon', 'mlat'
        xlong, ylong = 'Magnetic Longitude', 'Magnetic Latitude'
        xunits, yunits = 'degrees', 'degrees'
    else:
        raise ValueError(
            "create_netcdf: no recognized horizontal coordinate variables "
            "(expected Longitude/Latitude or mlon/mlat) in " + str(filename))

    with Dataset(filename, mode="w", format="NETCDF4") as ncfile:
        # Dimensions
        t = ncfile.createDimension('time', None)
        xdim = ncfile.createDimension(xname, nx)
        ydim = ncfile.createDimension(yname, ny)
        zdim = ncfile.createDimension('z', nz)

        # time!
        reftime = datetime.date(1965, 1, 1)
        time = ncfile.createVariable('time', np.float64, ('time',))
        time.units = 'seconds since ' + str(reftime)
        time.long_name = 'time'
        time[:] = [(data['time'] 
                    - datetime.datetime(reftime.year, reftime.month, reftime.day)
                    ).total_seconds()]

        if isVerbose:
            print(" --> Created dataset with dimensions:")
            [print(dim) for dim in ncfile.dimensions.items()]
        
        # Add in attributes. Version, etc.
        ncfile.title = f"{filename[:5]} GITM Outputs"
        ncfile.model = "GITM"
        ncfile.version = data['version']

        if isVerbose:
            print(" --> Attributes added. Current ncfile:")
            print(ncfile)

        geo_to_degrees(data)

        # We'll try to add the coordinates, if they can be added cleanly...
        if np.all(data[xsrc][0, 0, :] == data[xsrc]):
            xvar = ncfile.createVariable(xname, np.float64, (xname,))
            xvar[:] = data[xsrc][0, 0, :]
            xvar.units = xunits
            xvar.long_name = xlong

        # Latitude needs to be checked differently...
        diffarray = np.diff(data[ysrc], axis=2)
        if np.all(diffarray == diffarray[0, 0, 0]):
            yvar = ncfile.createVariable(yname, np.float64, (yname,))
            yvar[:] = data[ysrc][0, :, 0]
            yvar.units = yunits
            yvar.long_name = ylong

        # Altitude coordinate: geographic 3-D output only
        if 'Altitude' in data and np.all(
            data['Altitude'][:, 0, 0] == data['Altitude'].T
        ):
            alt = ncfile.createVariable('z', np.float64, ('z'))
            alt[:] = data['Altitude'][:, 0, 0] / 1000
            alt.units = 'km'
            alt.long_name = 'Altitude'

        # Then put the variables in
        for varname in data['vars']:
            newname = _resolve_varname(varname)
            thisvar = ncfile.createVariable(newname, np.float64,
                                            ('time', xname, yname, 'z'))
            thisvar[0, :, :, :] = data[varname].T
            units, longName = variable_attributes(data, varname)
            if units:
                thisvar.units = units
            thisvar.long_name = longName
            thisvar.gitm_name = data.get('gitm_names', {}).get(varname, varname)

    return

def append_netcdf(filename, data, isVerbose):

    if isVerbose:
        print(" --> file already found. appending...")

    with Dataset(filename, mode='a', format='NETCDF4') as ncfile:
        time = ncfile['time']

        reftime = datetime.datetime.strptime(time.units.split("since ")[-1], "%Y-%m-%d")
        time[len(time)] = (data["time"] - reftime).total_seconds()

        geo_to_degrees(data)
        for varname in data['vars']:
            newname = _resolve_varname(varname)
            ncfile[newname][-1, :, :, :] = data[varname].T

    return


def write_to_netcdf(file, data, combine=False, runname='', isVerbose=False):
    """
        Dispatcher for writing/appending netCDFs

    inputs:
        file (str): file name (that the bin would have been written to). Used to
            determine if the data is 2D/3D & whether we need to drop ghost cells
        data (dict): The gitm outputs.
        runname (str, optional): name to add to processed files. output format is:
            'runname_3DALL.nc', or if no runname is given its just '3DALL.nc'
        isVerbose (bool): whether to print extra info.

    """

    if combine:
        file = file.split('_')[0] + '.nc'
        if runname:
            file = runname + '_' + file
    else:
        file = file.replace('bin', 'nc')

    if file.startswith('1D'):
        raise ValueError("Cannot write netcdf files for 1D outputs yet!")

    if (isVerbose):
        print(' -> Writing NetCDF for: ', file, " to:", runname)

    if os.path.exists(file) and combine:
        append_netcdf(file, data, isVerbose)
    else:
        create_netcdf(file, data, isVerbose)

# ----------------------------------------------------------------------------
# 
# ----------------------------------------------------------------------------

def read_record_float(fp, nPoints):
    recLen = unpack(endChar+'l',fp.read(4))[0]
    values = np.array(unpack(endChar+'%id'%(nPoints),fp.read(recLen)))
    endLen = np.array(unpack(endChar+'l',fp.read(4))[0])
    return values
    
# ----------------------------------------------------------------------------
# Can this satellite file be converted? Returns the reason if not, else None.
# ----------------------------------------------------------------------------

def check_sat_file(satFile, data, write_nc):

    if write_nc:
        return 'satellite files cannot be written as netCDF'

    # One record per point. With #APPENDFILES GITM keeps adding times to the
    # same file, and only a single time can be converted.
    nPoints = data['nLonsTotal'] * data['nLatsTotal'] * data['nAltsTotal']
    with open(satFile, 'rb') as fp:
        recLen = unpack(endChar + 'l', fp.read(4))[0]
    if os.path.getsize(satFile) != nPoints * (recLen + 8):
        return 'it does not hold exactly one output time (written with #APPENDFILES?)'

    return None

# ----------------------------------------------------------------------------
# We want to eliminate all interior ghostcells, so we need to figure out
# whether we are on interior or exterior block, and then get the range of
# indices to be correct (i.e., include left ghosts or right ghosts or neither)
# ----------------------------------------------------------------------------

def determine_bounds(iBlock, nBlocks, nPts, nGCs):
    
    if (iBlock == 0):
        iWholeStart = 0
        iStart = 0
    else:
        iWholeStart = nGCs + iBlock * nPts
        iStart = nGCs
    if (iBlock == nBlocks - 1):
        iWholeEnd = nGCs + (iBlock + 1) * nPts + nGCs
        iEnd = nGCs + nPts + nGCs
    else:
        iWholeEnd = nGCs + (iBlock + 1) * nPts
        iEnd = nGCs + nPts
    return iWholeStart, iStart, iWholeEnd, iEnd

# ----------------------------------------------------------------------------
# 
# ----------------------------------------------------------------------------

def read_one_binary_file(file, nVars, nLons, nLats, nAlts, isVerbose = False, allow_missing = False):
    # Store in reversed order, due to the whole fortran / python order diff
    data = np.zeros((nVars, nAlts, nLats, nLons))
    if not os.path.exists(file):
        if allow_missing:
            if (isVerbose):
                print('   --> Block file not found (expected for skipped/regional blocks): ', file)
            # Unwritten regional blocks hold no data. Mark them NaN so downstream
            # consumers don't misread them as altitude=0 / value=0 samples.
            data[:] = np.nan
            return data
        else:
            raise FileNotFoundError(f"Required block file not found: {file}")
    if (isVerbose):
        print('   --> Reading file : ', file)
    fpin = open(file, 'rb')
    for iAlt in range(nAlts):
        for iLat in range(nLats):
            for iLon in range(nLons):
                data[:, iAlt, iLat, iLon] = read_record_float(fpin, nVars)
    fpin.close()
    return data

# ----------------------------------------------------------------------------
# Read one block from mpiio binary file.
# mpiio writes buffer(nV, nX, nY, nZ) at a fixed byte offset per block,
# in Fortran column-major order using float32 (MPI_REAL), no record markers.
# Returns array shaped (nVars, nAlts, nLats, nLons) to match
# read_one_binary_file.
# nX = nLons (with ghosts), nY = nLats (with ghosts), nZ = nAlts (with ghosts)
# ----------------------------------------------------------------------------

def read_mpiio_file(binfile, nVars, nX, nY, nZ, iBLK,
                    bytes_per_real=8, isVerbose=False):
    nWords = nVars * nX * nY * nZ
    offset = (iBLK - 1) * nWords * bytes_per_real
    dtype = np.float64 if bytes_per_real == 8 else np.float32

    if isVerbose:
        print('   --> Reading mpiio block %i from : %s' % (iBLK, binfile))
    with open(binfile, 'rb') as f:
        f.seek(offset)
        raw = np.frombuffer(f.read(nWords * bytes_per_real), dtype=dtype).copy()
    # Reshape in Fortran column-major order: buffer(nV, nX, nY, nZ), nV fastest.
    block = raw.reshape((nVars, nX, nY, nZ), order='F')
    # Reorder to (nVars, nAlts, nLats, nLons) = (nV, nZ, nY, nX)
    return block.transpose(0, 3, 2, 1)

# ----------------------------------------------------------------------------
#
# ----------------------------------------------------------------------------

def read_header(headerFile, isVerbose = False):

    if (isVerbose):
        print(' --> Reading file : ', headerFile)
    fpin = open(headerFile, 'r')
    lines = fpin.readlines()
    fpin.close()

    nGhostsLat = 2
    nGhostsLon = 2
    nGhostsAlt = 2
    useGhostCells = True

    nBlocksAlt = 1
    nBlocksLat = 1
    nBlocksLon = 1

    nVars = 0
    nAlts = 0

    isDone = False
    iLine = 0
    nLines = len(lines)

    def get_int(line):
        l7 = line[0:7]
        smashed = l7.replace(" ", "")
        return int(smashed)
    
    headerInfo = {}
    headerInfo['format'] = 'legacy' # Default is legacy format
    headerInfo['bytes_per_real'] = 8  # default: GITM compiled with -fdefault-real-8
    while (not isDone):
        line = lines[iLine].strip('\n')
        smashed = line.replace(" ", "")
        line = line.replace("  ", "")

        m = re.match(r'BLOCKS', smashed)
        if m:
            nBlocksAlt = get_int(lines[iLine + 1])
            nBlocksLat = get_int(lines[iLine + 2])
            nBlocksLon = get_int(lines[iLine + 3])
            iLine += 3

        m = re.match(r'NGHOSTCELLS', smashed)
        if m:
            nGhostsAlt = get_int(lines[iLine + 1])
            nGhostsLat = get_int(lines[iLine + 2])
            nGhostsLon = get_int(lines[iLine + 3])
            iLine += 3
            
        m = re.match(r'NOGHOSTCELLS', smashed)
        if m:
            nGhostsLat = 0
            nGhostsLon = 0
            nGhostsAlt = 0
            useGhostCells = False

        m = re.match(r'NUMERICAL', smashed)
        if m:
            nVars = get_int(lines[iLine + 1])
            headerInfo['nVars'] = nVars
            nAlts = get_int(lines[iLine + 2])
            nLats = get_int(lines[iLine + 3])
            nLons = get_int(lines[iLine + 4])
            iLine += 4
            if (nLons == 1):
                nGhostsLon = 0
            if (nLats == 1):
                nGhostsLat = 0

        m = re.match(r'VARIABLE', smashed)
        if m:
            headerInfo['vars'] = []
            # The name as GITM wrote it (spaces kept), for netCDF gitm_name
            headerInfo['gitm_names'] = {}
            for iV in range(headerInfo['nVars']):
                v = lines[iLine + 1 + iV][7:]
                v = v.strip('\n')
                v = v.replace(" ", "")
                nv = re.sub('!U', '', v)
                nv = re.sub('!N', '', nv)
                nv = re.sub('!D', '', nv)
                if (isVerbose):
                    print('   --> Var ', iV, ': ', nv)
                headerInfo['vars'].append(nv)
                raw = lines[iLine + 1 + iV][7:].strip()
                for marker in ('!U', '!N', '!D'):
                    raw = raw.replace(marker, '')
                headerInfo['gitm_names'][nv] = raw
            
        m = re.match(r'TIME', smashed)
        if m:
            iYear = get_int(lines[iLine + 1])
            iMonth = get_int(lines[iLine + 2])
            iDay = get_int(lines[iLine + 3])
            iHour = get_int(lines[iLine + 4])
            iMinute = get_int(lines[iLine + 5])
            iSecond = get_int(lines[iLine + 6])
            iMilli = get_int(lines[iLine + 7])
            headerInfo['time'] = \
                datetime.datetime(iYear, iMonth, iDay, iHour, iMinute, iSecond,
                                  iMilli * 1000)
            iLine += 4

        m = re.match(r'FORMAT', smashed)
        if m:
            fmt = lines[iLine + 1].strip().replace(" ", "")
            headerInfo['format'] = fmt
            iLine += 1

        m = re.match(r'PRECISION', smashed)
        if m:
            headerInfo['bytes_per_real'] = get_int(lines[iLine + 1])
            iLine += 1

        m = re.match(r'VERSION', smashed)
        if m:
            line = lines[iLine + 1]
            smashed = line.replace(" ", "")
            headerInfo['version'] = float(smashed)

        m = re.match(r'END', smashed)
        if m:
            isDone = True
        iLine += 1
        if (iLine >= nLines):
            isDone = True

    headerInfo['useGhostCells'] = useGhostCells
    headerInfo['nLons'] = nLons - 2 * nGhostsLon
    headerInfo['nBlocksLon'] = nBlocksLon
    headerInfo['nGhostsLon'] = nGhostsLon

    headerInfo['nLats'] = nLats - 2 * nGhostsLat
    headerInfo['nBlocksLat'] = nBlocksLat
    headerInfo['nGhostsLat'] = nGhostsLat
    
    headerInfo['nAlts'] = nAlts - 2 * nGhostsAlt
    headerInfo['nBlocksAlt'] = nBlocksAlt
    headerInfo['nGhostsAlt'] = nGhostsAlt
    
    return headerInfo

# ----------------------------------------------------------------------------
# 
# ----------------------------------------------------------------------------

def remove_files(header, write_nc=False, isVerbose=False):

    if (isVerbose):
        print('  --> removing files associated with : ', header)
    headerInfo = read_header(header, isVerbose = isVerbose)
    fmt = headerInfo.get('format', 'legacy')

    if fmt == 'mpiio':
        # mpiio: .bin was overwritten with merged output
        # Only the .header stub needs to be removed.
        command = 'rm -f ' + header
        if (isVerbose):
            print('     --> running command : ' + command)
        os.system(command)
        
        rawFile = header.replace('.header', '.raw')
        command = 'rm -f ' + rawFile
        os.system(command)
        
        if write_nc:
            # mpiio writes a .bin and a .header. The .nc replaces the .bin, so
            # remove that too.
            command = 'rm -f ' + header.replace('.header', '.bin')
            if (isVerbose):
                print('     --> running command : ' + command)
            os.system(command)
    else:
        # legacy: remove per-block .bNNNN files and .header
        iBlock = 1
        for _ in range(headerInfo['nBlocksAlt']):
            for _ in range(headerInfo['nBlocksLat']):
                for _ in range(headerInfo['nBlocksLon']):
                    cBlock = '.b%4.4i' % iBlock
                    file = header.replace('.header', cBlock)
                    command = 'rm -f ' + file
                    if (isVerbose):
                        print('     --> running command : ' + command)
                    os.system(command)
                    iBlock += 1
        # a satellite file has a .sat in place of the block files
        command = 'rm -f ' + header.replace('.header', '.sat')
        os.system(command)
        command = 'rm -f ' + header
        if (isVerbose):
            print('     --> running command : ' + command)
        os.system(command)
    return

# ----------------------------------------------------------------------------
# 
# ----------------------------------------------------------------------------

def process_one_file(header, isVerbose = False, dowrite=True, 
                     write_nc=False, combine=False, runname='', doRemove=True):

    fileOut = header.replace('.header','.bin')

    print(' -> Processing : ', header)
    headerInfo = read_header(header, isVerbose = isVerbose)

    fpin = open(header, 'r')
    lines = fpin.readlines()
    fpin.close()

    data = {}
    # Move all of the header info into the data dictionary:
    for key in headerInfo.keys():
        if (isVerbose):
            print('   -> found key in header : ', key)
            print('      value : ', headerInfo[key])
        data[key] = headerInfo[key]

    # Get netCDF attributes from output_schema.csv
    data['outputType'] = os.path.basename(header).split('_')[0]
    data['schema'] = read_output_schema(os.path.dirname(os.path.abspath(header)))

    data['nLonsTotal'] = data['nBlocksLon'] * data['nLons'] + 2 * data['nGhostsLon']
    data['nLatsTotal'] = data['nBlocksLat'] * data['nLats'] + 2 * data['nGhostsLat']
    data['nAltsTotal'] = data['nBlocksAlt'] * data['nAlts'] + 2 * data['nGhostsAlt']
    
    for iVar in np.arange(data['nVars']):
        v = data['vars'][iVar]
        # Make the data array in reverse order so that it will write out correctly:
        data[v] = np.zeros((data['nAltsTotal'], data['nLatsTotal'], data['nLonsTotal']))

    fmt = data.get('format', 'legacy')

    # Satellite output (#SATELLITES) is always legacy, and is a single block
    # in a .sat file where a grid output has its .b0001 ... block files.
    satFile = header.replace('.header', '.sat')
    if os.path.exists(header.replace('.header', '.b0001')) or not os.path.exists(satFile):
        satFile = None
    if satFile is not None:
        problem = check_sat_file(satFile, data, write_nc)
        if problem:
            print('    Skipping satellite file ' + satFile + ': ' + problem)
            return

    mpiio_bin = None
    if fmt == 'mpiio':
        mpiio_bin = header.replace('.header', '.raw')
        if not os.path.exists(mpiio_bin):
            mpiio_bin = header.replace('.header', '.bin')
            
    bytes_per_real = data.get('bytes_per_real', 8)
    nX = data['nLons'] + 2 * data['nGhostsLon']
    nY = data['nLats'] + 2 * data['nGhostsLat']
    nZ = data['nAlts'] + 2 * data['nGhostsAlt']

    # Now read in all of the binary files and put the data where it belong:
    iBlock = 1
    for iAltBlock in range(data['nBlocksAlt']):
        for iLatBlock in range(data['nBlocksLat']):
            for iLonBlock in range(data['nBlocksLon']):
                if fmt == 'mpiio':
                    oneFile = read_mpiio_file(mpiio_bin, data['nVars'],
                                              nX, nY, nZ, iBlock,
                                              bytes_per_real=bytes_per_real,
                                              isVerbose=isVerbose)
                else:
                    cBlock = '.b%4.4i' % iBlock
                    file = header.replace('.header', cBlock)
                    if satFile is not None:
                        file = satFile
                    is_regional = "HME" in header
                    oneFile = read_one_binary_file(file, data['nVars'],
                                                   nX, nY, nZ,
                                                   isVerbose=isVerbose,
                                                   allow_missing=is_regional)

                iWholeLonStart, iLonStart, iWholeLonEnd, iLonEnd = \
                    determine_bounds(iLonBlock, \
                                     data['nBlocksLon'], data['nLons'], data['nGhostsLon'])
                iWholeLatStart, iLatStart, iWholeLatEnd, iLatEnd = \
                    determine_bounds(iLatBlock, \
                                     data['nBlocksLat'], data['nLats'], data['nGhostsLat'])
                iWholeAltStart, iAltStart, iWholeAltEnd, iAltEnd = \
                    determine_bounds(iAltBlock, \
                                     data['nBlocksAlt'], data['nAlts'], data['nGhostsAlt'])
                iLonOff = iLonStart - iWholeLonStart
                iLatOff = iLatStart - iWholeLatStart
                iAltOff = iAltStart - iWholeAltStart
                for iVar in np.arange(data["nVars"]):
                    v = data["vars"][iVar]
                    data[v][iWholeAltStart:iWholeAltEnd, \
                            iWholeLatStart:iWholeLatEnd, \
                            iWholeLonStart:iWholeLonEnd] = \
                                oneFile[iVar][iAltStart:iAltEnd, \
                                              iLatStart:iLatEnd, \
                                              iLonStart:iLonEnd]
                iBlock += 1
        
    if dowrite:
        if write_nc:
            if canWriteCDF:
                write_to_netcdf(fileOut, data, runname=runname, combine=combine,
                                 isVerbose=isVerbose)
            else:
                raise ImportError("Cant import netCDF4")
        else: # default !!
            tmpFile = fileOut + ".tmp"
            write_gitm_file(tmpFile, data, isVerbose = isVerbose)
            
            if fmt == 'mpiio' and not doRemove:
                rawFile = header.replace('.header', '.raw')
                # If we're reading from .bin, rename it to .raw before replacing
                if not os.path.exists(rawFile) and os.path.exists(fileOut):
                    os.rename(fileOut, rawFile)
                    
            os.replace(tmpFile, fileOut)
        if doRemove:
            remove_files(header, write_nc=write_nc, isVerbose=isVerbose)
        return

    # return data if dowrite is false (for debugging)
    return data

#########################################
##              Wrappers               ##
#########################################

def process_file_list(headers, dowrite=True, doRemove=True,
                      write_nc=False, combine=False, runname='',
                      isVerbose=False):
    for h in headers:
        process_one_file(h, dowrite=dowrite, doRemove=doRemove,
                         write_nc=write_nc, combine=combine, runname=runname,
                         isVerbose=isVerbose, 
                        )

def post_process_gitm(dir, doRemove, isVerbose = False,
                      write_nc=False, combine=False, runname='', nProcs=1):

    # Get into the correct directory for processing
    processDir = dir
    if (not os.path.exists(processDir)):
        print('Processing directory doesnt exist: ', processDir)
        print('Make sure to put in a valid -dir= ')
        exit()
    # Move into the UA/data directory
    if (isVerbose):
        print('Moving into processing directory : ', processDir)
    cwd = os.getcwd()
    os.chdir(processDir)

    # Get list of header files to process:
    headers = sorted(glob('*.header'))
    if (isVerbose):
        print('Found %i files to process' % len(headers))
    elif len(headers) == 0:
        print(" -> Did not find any files to process.")
    
    # Separate out files that can be processed by Fortran PostGITM.exe
    # PostGITM.exe is linked into the run directory: two levels above UA/data,
    # or where we were called from if #DIRECTORIES moved the outputs elsewhere.
    post_exe = next((exe for exe in ("../../PostGITM.exe", os.path.join(cwd, "PostGITM.exe"))
                     if os.path.exists(exe)), None)
    use_post_exe = post_exe is not None
    python_headers = []

    for head in headers:
        fmt = read_header(head).get('format', 'legacy')

        # PostGITM.exe only understands legacy per-block format.
        if fmt == 'legacy' and use_post_exe:
            if (isVerbose):
                print(f' --> Processing {head} (format: {fmt})')
            if write_nc:
                raise ValueError(
                    "Cannot use PostGITM and netCDF at the same time, yet."
                    "\n  >> either remove PostGITM.exe or disable -nc option")
            # Use the legacy Fortran postprocessor (faster).
            run(f"echo {head} | {post_exe} ", check=True, shell=True)
            if (doRemove):
                remove_files(head, write_nc=write_nc, isVerbose=isVerbose)
        else:
            python_headers.append(head)

    if not python_headers:
        if (isVerbose):
            print('Moving into old directory : ', cwd)
        os.chdir(cwd)
        return True

    if nProcs > 1:
        if write_nc and combine:
            # Group by output type to maintain sequential writes per-type
            headers_by_type = {}
            for head in python_headers:
                thisType = head.split('_')[0]
                headers_by_type.setdefault(thisType, []).append(head)
            
            arglists = [(hlist, isVerbose, True, write_nc, combine, runname, doRemove) 
                        for hlist in headers_by_type.values()]
            
            with Pool(min(nProcs, len(arglists))) as pool:
                pool.starmap(process_file_list, arglists)
        else:
            arglists = [(head, isVerbose, True, write_nc, combine, runname, doRemove) 
                        for head in python_headers]
            with Pool(nProcs) as pool:
                pool.starmap(process_one_file, arglists)
    else:
        # Sequential processing
        for head in python_headers:
            if (isVerbose):
                fmt = read_header(head).get('format', 'legacy')
                print(f' --> Processing {head} (format: {fmt})')
            process_one_file(head, isVerbose=isVerbose, write_nc=write_nc, 
                             combine=combine, runname=runname, doRemove=doRemove)

    if (isVerbose):
        print('Moving into old directory : ', cwd)
    os.chdir(cwd)
            
    return True
    
# ----------------------------------------------------------------------------
# Main Code
# ----------------------------------------------------------------------------

if __name__ == '__main__':

    # Get the input arguments
    args = get_args_pgitm()

    doPrint = args.v
    doRemove = not args.norm
    
    if (args.header != 'none'):
        data = process_one_file(args.header, isVerbose = doPrint, doRemove=doRemove)
        exit()

    post_process_gitm(args.dir, doRemove, isVerbose = doPrint)

    
    
