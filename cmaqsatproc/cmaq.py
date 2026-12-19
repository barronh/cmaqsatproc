__all__ = ['open_griddesc', 'open_ioapi']

import xarray as xr

known_overpasstimes = dict(
    aura=13.75,
    terra=10.5,
    aqua=13.5,
    metop_am=9.5,
    metop_pm=21.5,
)

default_griddesc_txt = b"""' '
'LATLON'
  1  0.0 0.0 0.0 0.0 0.0
'POLSTE_HEMI'
  6         1.000        45.000       -98.000       -98.000        90.000
'LamCon_40N_97W'
  2        33.000        45.000       -97.000       -97.000        40.000
'LamCon_25N_95W'
  2        25.000        25.000       -95.000       -95.000        25.000
'LamCon_HRRR'
  2        38.500        38.500       -97.500       -97.500        38.500
' '
'US_1deg'
'LATLON'              -140.00        20.0      1.0      1.0   90   40 1
'US_0pt1deg'
'LATLON'              -140.00        20.0      0.1      0.1  900  400 1
'global_1deg'
'LATLON'              -180.00       -90.0      1.0      1.0  360  180 1
'global_0pt1deg'
'LATLON'              -180.00       -90.0      0.1      0.1 3600 1800 1
'global_2x2.5'
'LATLON'              -181.25       -89.0      2.5      2.0  144   89 1
'global_4x5'
'LATLON'              -182.50       -88.0      5.0      4.0   72   44 1
'108NHEMI2'
'POLSTE_HEMI'     -10098000.0 -10098000.0 108000.0 108000.0  187  187 1
'324NHEMI2'
'POLSTE_HEMI'     -10098000.0 -10098000.0 324000.0 324000.0   63   63 1
'1188NHEMI2'
'POLSTE_HEMI'     -10098000.0 -10098000.0 1188000. 1188000.   17   17 1
'972US1'
'LamCon_40N_97W'   -2556000.0  -1728000.0 972000.0 972000.0   6    4 1
'324US1'
'LamCon_40N_97W'   -2556000.0  -1728000.0 324000.0 324000.0   17   12 1
'108US1'
'LamCon_40N_97W'   -2556000.0  -1728000.0 108000.0 108000.0   51   34 1
'36US1'
'LamCon_40N_97W'   -2556000.0  -1728000.0  36000.0  36000.0  153  100 1
'12US1'
'LamCon_40N_97W'   -2556000.0  -1728000.0  12000.0  12000.0  459  299 1
'4US1'
'LamCon_40N_97W'   -2556000.0  -1728000.0   4000.0   4000.0 1377  897 1
'1US1'
'LamCon_40N_97W'   -2556000.0  -1728000.0   1000.0   1000.0 5508 3588 1
'12US2'
'LamCon_40N_97W'   -2412000.0  -1620000.0  12000.0  12000.0  396  246 1
'4US2'
'LamCon_40N_97W'   -2412000.0  -1620000.0   4000.0   4000.0 1188  738 1
'1US2'
'LamCon_40N_97W'   -2412000.0  -1620000.0   1000.0   1000.0 4752 2952 1
'36US3'
'LamCon_40N_97W'   -2952000.0  -2772000.0  36000.0  36000.0  172  148 1
'12US3'
'LamCon_40N_97W'   -2952000.0  -2772000.0  12000.0  12000.0  516  444 1
'4US3'
'LamCon_40N_97W'   -2952000.0  -2772000.0   4000.0   4000.0 1548 1332 1
'1US3'
'LamCon_40N_97W'   -2952000.0  -2772000.0   1000.0   1000.0 4644 3996 1
'108US3'
'LamCon_40N_97W'   -2952000.0  -2772000.0 108000.0 108000.0   60   50 1
'NAQFC_CONUS'
'LamCon_25N_95W' -4226153.11044303 -834746.472325356 5079.0 5079.0  1473 1025 1
'HRRR3K'
'LamCon_HRRR' -2699020.14252193 -1588806.15255666 3000.0 3000.0 1799 1059 1
' '"""
# HRRR/NAQFC earth_radius=6371229. must use


# All GRIDDESC definitions come in pairs of lines. The first is the name and
# the second is either all numeric for projections or, for grids, a string
#  projection name followed by numeric grid definitions
_prjattrkeys = ['GDTYP', 'P_ALP', 'P_BET', 'P_GAM', 'XCENT', 'YCENT']
_gdattrkeys = [
    'PRJNAME', 'XORIG', 'YORIG', 'XCELL', 'YCELL', 'NCOLS',
    'NROWS', 'NTHIK'
]


def griddesc(griddesc_txt):
    from collections import OrderedDict
    import re
    gddefns = OrderedDict()
    prjdefns = OrderedDict()
    # Clean up GRIDDESC
    # Replace commas with spaces
    griddesc_txt = griddesc_txt.replace(',', ' ')
    # Remove comments prefixed by !
    griddesc_txt = '\n'.join([
        gdl.split('!')[0].strip()
        for gdl in griddesc_txt.split('\n')
    ])
    dble = re.compile(r'([\d.])[Dd]([\d])')
    griddesc_txt = dble.sub(r'\1e\2', griddesc_txt)
    # lines with ' ' are separators and blank shouldn't happen
    reallines = [
        _l for _l in griddesc_txt.split('\n')
        if _l.strip() not in ("''", "' '", "")
    ]
    for name, defn in zip(reallines[0:-1:2], reallines[1::2]):
        name = name.strip('\'" \t')  # remove any quotes and whitespace
        values = defn.split()
        if "'" in defn:
            gddefn = dict(zip(_gdattrkeys, values))
            gddefn['PRJNAME'] = gddefn['PRJNAME'].strip('\'" \t')
            gddefn['GDNAM'] = name
            gddefn['XORIG'] = float(gddefn['XORIG'])
            gddefn['YORIG'] = float(gddefn['YORIG'])
            gddefn['XCELL'] = float(gddefn['XCELL'])
            gddefn['YCELL'] = float(gddefn['YCELL'])
            gddefn['NCOLS'] = int(gddefn['NCOLS'])
            gddefn['NROWS'] = int(gddefn['NROWS'])
            gddefn['NTHIK'] = int(gddefn['NTHIK'])
            gddefns[name] = gddefn
        else:
            prjdefn = dict(zip(_prjattrkeys, values))
            prjdefn['PRJNAME'] = name
            prjdefn['GDTYP'] = int(prjdefn['GDTYP'])
            prjdefn['P_ALP'] = float(prjdefn['P_ALP'])
            prjdefn['P_BET'] = float(prjdefn['P_BET'])
            prjdefn['P_GAM'] = float(prjdefn['P_GAM'])
            prjdefn['XCENT'] = float(prjdefn['XCENT'])
            prjdefn['YCENT'] = float(prjdefn['YCENT'])
            prjdefns[name] = prjdefn
    for name, defn in gddefns.items():
        defn.update(prjdefns[defn['PRJNAME']])
        if name.strip().upper() in ('NAQFC_CONUS', 'HRRR3K'):
            # HRRR/NAQFC earth_radius=6371229. must use
            defn.setdefault('earth_radius', 6371229.0)
        else:
            defn.setdefault('earth_radius', 6370000.0)
    return gddefns


def griddesc_from_attrs(attrs):
    """
    Create an xarray Dataset that defines a CMAQ grid using attributes
    supplied by the user. A minimum number of attributes is required:
    GDTYP, P_ALP, P_BET, P_GAM, XCENT, YCENT
    GDNAM, NCOLS, NROWS, XCELL, YCELL, XORIG, YORIG, NTHIK

    For attribute definitions, see https://www.cmascenter.org/ioapi/
    documentation/all_versions/html/GRIDS.html.

    Arguments
    ---------
    attrs : dict
        IOAPI attritbutes (e.g, attrs=dict(NCOLS=3, NROWS=2, ...))
    GDNAM: str
        Name of grid as defined in GRIDDESC file
    gdpath : str
        Path to GRIDDESC file. If None (default), use contents of
        default_griddesc_txt instead. default_griddesc_txt can be modified
        directly, although that is discouraged.

    Returns
    ---------
    gf : xarray.Dataset
        File with coordinates based on GDNAM in gdpath
    """
    import numpy as np
    attrs['crs'] = get_proj4string(attrs)
    outf = xr.Dataset(
        data_vars=dict(),
        coords=dict(
            ROW=np.arange(attrs['NROWS']) + 0.5,
            COL=np.arange(attrs['NCOLS']) + 0.5,
        ), attrs=attrs
    )
    return outf


def open_griddesc(GDNAM, gdpath=None):
    """
    Create an xarray Dataset that defines a CMAQ grid using GRIDDESC

    Arguments
    ---------
    GDNAM: str
        Name of grid as defined in GRIDDESC file
    gdpath : str
        Path to GRIDDESC file. If None (default), use contents of
        default_griddesc_txt instead. default_griddesc_txt can be modified
        directly, although that is discouraged.

    Returns
    ---------
    gf : xarray.Dataset
        File with coordinates based on GDNAM in gdpath
    """
    import os
    if gdpath is None:
        griddesc_txt = default_griddesc_txt.decode()
    else:
        if os.path.exists(gdpath):
            griddesc_txt = open(gdpath).read()
        else:
            griddesc_txt = gdpath

    gdattrs = griddesc(griddesc_txt)
    attrs = gdattrs[GDNAM]
    outf = griddesc_from_attrs(attrs)
    return outf


def get_proj4string(attrs):
    """
    Return a proj4 string from IOAPI attributes supplied by the user.

    Typical attributes required include:
    GDTYP, P_ALP, P_BET, P_GAM, XCENT, YCENT
    GDNAM, NCOLS, NROWS, XCELL, YCELL, XORIG, YORIG, NTHIK

    The file can have earth_radius to explicitly set the radius of the
    earth.

    For attribute definitions, see https://www.cmascenter.org/ioapi/
    documentation/all_versions/html/GRIDS.html.
    """
    import copy
    import warnings
    import os

    popts = copy.copy(attrs)
    ENV_IOAPI_ISPH = os.environ.get('IOAPI_ISPH', '6370000.')
    er = popts['R'] = popts.get('earth_radius', float(ENV_IOAPI_ISPH))
    if popts.get('GDNAM', '').strip().upper() in ('NAQFC_CONUS', 'HRRR3K'):
        if er != 6371229.0:
            warnings.warn(f'Grid expects earth_radius=6371229.0, got {er}')
    popts['x_0'] = -attrs['XORIG']
    popts['y_0'] = -attrs['YORIG']

    if popts['GDTYP'] == 1:
        projtmpl = '+proj=lonlat +lat_0={YCENT} +lon_0={XCENT} +R={R} +no_defs'
    elif popts['GDTYP'] == 2:
        projtmpl = (
            '+proj=lcc +lat_0={YCENT} +lon_0={P_GAM} +lat_1={P_ALP}'
            + ' +lat_2={P_BET} +x_0={x_0} +y_0={y_0} +R={R} +to_meter={XCELL}'
            + ' +no_defs'
        )
    elif popts['GDTYP'] == 6:
        popts['lat_0'] = popts['P_ALP'] * 90
        projtmpl = (
            '+proj=stere +lat_0={lat_0} +lat_ts={P_BET} +lon_0={P_GAM}'
            + ' +x_0={x_0} +y_0={y_0} +R={R} +to_meter={XCELL} +no_defs'
        )
    elif popts['GDTYP'] == 7:
        projtmpl = (
            '+proj=merc +lat_ts=0 +lon_0={XCENT}'
            + ' +x_0={x_0} +y_0={y_0} +R={R} +to_meter={XCELL} +no_defs'
        )
    else:
        return None
    return projtmpl.format(**popts)


def open_ioapi(path, **kwargs):
    """
    Open an IOAPI file in NetCDF format using xarray and construct coordinate
    variables. (time based on TFLAG or properties, ROW/COL in projected space,
    and LAY based on VGTYP, VGLVLS, and VGTOP)

    Arguments
    ---------
    path : str
        Path to the IOAPI file in NetCDF format
    kwargs : mappable
        Passed to xarray.open_dataset as keyword arguments

    Returns
    ---------
    qf : xarray.Dataset
        File with data and coordinates based on path
    """
    import xarray as xr

    qf = xr.open_dataset(path, **kwargs)
    qf.csp.add_coords(inplace=True)

    return qf


@xr.register_dataset_accessor("csp")
class CmaqSatProcAccessor:
    def __init__(self, xarray_obj):
        self._obj = xarray_obj

    def add_coords(self, inplace=True):
        """
        Add TSTEP, LAY, ROW, and COL coordinates based file.
        """
        import pandas as pd
        import warnings
        import numpy as np
        from datetime import datetime

        if inplace:
            qf = self._obj
        else:
            qf = self._obj.copy()

        if 'TFLAG' in qf.data_vars:
            tflag = qf.data_vars['TFLAG'][:, 0].values.copy()
            if (tflag[:, 0] < 1).all():
                sdate = qf.attrs.get('SDATE', 0)
                if sdate < 1:
                    sdate = 1970001
                tflag[:, 0] = sdate
            times = pd.to_datetime([
                datetime.strptime(f'{JDATE}T{TIME:06d}', '%Y%jT%H%M%S')
                for JDATE, TIME in tflag
            ])
        elif 'TSTEP' in qf.coords:
            tstep = qf.coords['TSTEP']
            if tstep.size == 1:
                tstep = [tstep]
            times = [
                datetime(
                    t.dt.year, t.dt.month, t.dt.day, t.dt.hour, t.dt.minute,
                    t.dt.second
                ) for t in tstep
            ]
        else:
            SDATE = qf.SDATE
            if SDATE < 1:
                SDATE = 1970001
            date = datetime.strptime(f'{SDATE}T{qf.STIME:06d}', '%Y%jT%H%M%S')
            nt = qf.sizes['TSTEP']
            dm = (qf.attrs['TSTEP'] % 10000) // 100
            ds = (qf.attrs['TSTEP'] % 100)
            dh = qf.attrs['TSTEP'] // 10000 + dm / 60 + ds / 3600.
            if nt == 1 and dh == 0:
                dh = 1
            times = pd.date_range(date, periods=nt, freq=f'{dh}h')

        qf.coords['TSTEP'] = times
        nz = qf.sizes.get('LAY', 1)
        nze = nz + 1
        vglvls = np.linspace(1, 0, nze)
        vglvls = qf.attrs.get('VGLVLS', vglvls)
        # CAMx files have VGLVLS == 0
        if np.allclose(vglvls, 0):
            vglvls = np.arange(.5, vglvls.size)
        # CAMx files sometimes have VGLVLS = [0] even with NZ > 0
        if vglvls.size != (qf.sizes['LAY'] + 1):
            vglvls = np.linspace(1, 0, nze)
        qf.coords['LAY'] = (vglvls[1:] + vglvls[:-1]) / 2

        crs = get_proj4string(qf.attrs)
        if crs is None:
            warnings.warn((
                'Unknown project ({GDTYP}); currently support lonlat (1),'
                + ' lcc (2), polar stereograpic (6), equatorial mercator (7)'
            ).format(GDTYP=qf.attrs['GDTYP']))
        else:
            qf.attrs['crs'] = crs
            row = np.arange(qf.sizes['ROW']) + 0.5
            col = np.arange(qf.sizes['COL']) + 0.5
            if qf.GDTYP == 1:
                row = row * qf.attrs['YCELL'] + qf.attrs['YORIG']
                col = col * qf.attrs['XCELL'] + qf.attrs['XORIG']
            qf.coords['ROW'] = row
            qf.coords['COL'] = col

        return qf

    def to_ioapi(self, reset_index=True, drop=True):
        """
        Infer standard IOAPI properties (including TFLAG) as possible.
        """
        import numpy as np
        import pandas as pd
        import xarray as xr

        now = pd.to_datetime('now')
        jnow = np.int32(now.strftime('%Y%j'))
        tnow = np.int32(now.strftime('%H%M%S'))
        outf = self._obj.copy()

        for k in outf.data_vars:
            if k == 'TFLAG':
                continue
            outvar = self._obj[k]
            dims = outvar.dims
            if 'LAY' not in dims:
                outvar = outvar.expand_dims(LAY=1)
            if 'TSTEP' not in dims:
                outvar = outvar.expand_dims(TSTEP=1)
            outf[k] = outvar.transpose('TSTEP', 'LAY', 'ROW', 'COL')
            defattrs = dict(
                units='unknown', long_name=k.ljust(16), var_desc=k.ljust(80)
            )
            defattrs.update(outf[k].attrs)
            outf[k].attrs.update(defattrs)

        outkeys = [k for k in outf.data_vars if k != 'TFLAG']
        nv = np.int32(len(outkeys))

        nl = np.int32(outf.sizes.get('LAY', 1))
        vglvls = np.linspace(0, 1, nl + 1, dtype='f')[::-1]
        vgtyp = np.int32(-9999)
        vgtop = np.float32(5000)
        sdate = np.int32(-635)

        defattrs = {
            'EXEC_ID': 'NA'.ljust(80), 'IOAPI_VERSION': 'NA'.ljust(80),
            'UPNAM': 'cmaqsatproc     ', 'FTYPE': np.int32(1), 'NLAYS': nl,
            'VGTOP': vgtop, 'VGLVLS': vglvls, 'VGTYP': vgtyp,
            'WDATE': jnow, 'CDATE': jnow, 'WTIME': tnow, 'CTIME': tnow,
            'SDATE': sdate, 'STIME': np.int32(0), 'TSTEP': np.int32(0),
            'NVARS': nv, 'VAR-LIST': ''.join([k.ljust(16) for k in outkeys]),
            'FILEDESC': 'Unknown'.ljust(80),
            'HISTORY': f'Created {now:%Y-%m-%dT%H:%M:%S}'.ljust(80),
        }

        # Overwrite any pre-existing values
        defattrs.update(self._obj.attrs)
        outf.attrs.update(defattrs)
        outf.csp.add_coords(inplace=True)

        if 'TFLAG' in self._obj.data_vars:
            tflag = self._obj['TFLAG']
            tstep = self._obj.attrs.get('TSTEP', 0)
        else:
            jday = (
                outf.coords['TSTEP'].dt.year * 1000
                + outf.coords['TSTEP'].dt.dayofyear
            )
            time = outf.coords['TSTEP'].dt.strftime('%H%M%S').astype('i')
            tflag = np.array([jday, time]).T[:, None, :].repeat(nv, 1)
            tflag = xr.DataArray(
                tflag, dims=('TSTEP', 'VAR', 'DATE-TIME',),
                attrs=dict(
                    units='<YYYYJJJ,HHMMSS>', long_name='TFLAG'.ljust(16),
                    var_desc='TFLAG'.ljust(80),
                )
            )
            if outf.sizes['TSTEP'] > 1:
                dt = np.diff(outf.coords['TSTEP']).mean().astype('l') / 1e9
                dth = dt // 3600
                dtm = (dt % 3600) // 60
                dts = dt % 60
                tstep = f'{dth:.0f}{dtm:02.0f}{dts:02.0f}'
            else:
                tstep = outf.attrs.get('TSTEP', 0)

        outf['TFLAG'] = tflag
        outf.attrs['SDATE'] = np.int32(outf['TFLAG'][0, 0, 0])
        outf.attrs['STIME'] = np.int32(outf['TFLAG'][0, 0, 1])
        outf.attrs['TSTEP'] = np.int32(tstep)
        outf.attrs['WDATE'] = defattrs['WDATE']
        outf.attrs['WTIME'] = defattrs['WTIME']
        outf = outf[['TFLAG'] + outkeys]
        if reset_index:
            outf = outf.reset_index(
                ['TSTEP', 'LAY', 'ROW', 'COL'], drop=drop
            )
        return outf

    @property
    def proj4string(self):
        if not hasattr(self, '_proj4string'):
            self._proj4string = get_proj4string(self._obj.attrs)
        return self._proj4string

    @property
    def proj(self):
        if not hasattr(self, '_proj'):
            import pyproj
            self._proj = pyproj.Proj(self.proj4string)
        return self._proj

    @property
    def cno(self):
        if not hasattr(self, '_cno'):
            import pycno
            self._cno = pycno.cno(proj=self.proj)
        return self._cno

    @property
    def geodf(self):
        if not hasattr(self, '_geodf'):
            import numpy as np
            import pandas as pd
            import geopandas as gpd
            from shapely import polygons
            attrs = self._obj.attrs
            rows = self._obj['ROW'].values
            cols = self._obj['COL'].values
            if attrs['GDTYP'] == 1:
                ys = attrs['YORIG'] + rows * attrs['YCELL']
                xs = attrs['XORIG'] + cols * attrs['XCELL']
                dx = attrs['XCELL'] / 2
                dy = attrs['YCELL'] / 2
            else:
                ys = rows
                xs = cols
                dy = dx = 0.5
            midx = pd.MultiIndex.from_product([rows, cols])
            midx.names = 'ROW', 'COL'

            # polygons is substatially faster than iterative boxes
            XS, YS = np.meshgrid(xs, ys)
            # counter-clock-wise order and orientation of shpaley.box
            # [(maxx, miny), (maxx, maxy), (minx, maxy), (minx, miny)]
            # largely to make tests.test_cmaq.test_cmaqgrid_geodf pass
            dx = np.array([dx, dx, -dx, -dx])
            dy = np.array([-dy, dy, dy, -dy])
            XS = XS.ravel()[:, None] + dx
            YS = YS.ravel()[:, None] + dy
            # npoints, 4-corners, x-y
            coords = np.stack([XS, YS], axis=2)
            geoms = polygons(coords)

            self._geodf = gpd.GeoDataFrame(
                geometry=geoms, index=midx, crs=self.proj4string
            )

        return self._geodf

    @property
    def exterior(self):
        """
        Exterior polygon using row/col exterior points. This is archived
        from the dataframe once for efficiency.
        """
        if not hasattr(self, '_bbox'):
            import geopandas as gpd
            import numpy as np
            from shapely.geometry import Polygon

            nr = self._obj.attrs['NROWS']
            nc = self._obj.attrs['NCOLS']
            rowc = self._obj['ROW'].values
            colc = self._obj['COL'].values
            rows = np.append(rowc - 0.5, rowc[-1] + 0.5)
            cols = np.append(colc - 0.5, colc[-1] + 0.5)
            se = np.array([cols, cols * 0])
            ee = np.array([rows * 0 + nc + 1, rows])
            ne = np.array([cols[::-1], cols * 0 + nr + 1])
            we = np.array([rows * 0, rows[::-1]])
            points = np.concatenate([se, ee, ne, we], axis=1)
            self._bbox = gpd.GeoDataFrame(
                geometry=[Polygon(points.T)], crs=self.proj4string
            )

        return self._bbox

    def bbox(self, crs=4326):
        """
        Arguments
        ---------
        crs : scalar
            Coordinate reference system accepted by geopandas.

        Returns
        -------
        (swlon, swlat, nelon, nelat)
        """
        import numpy as np

        g = self.exterior.to_crs(crs)
        ge = g.geometry.iloc[0].envelope.exterior
        nelon, nelat = np.max(ge.xy, axis=1)
        swlon, swlat = np.min(ge.xy, axis=1)
        if self._obj.attrs['GDTYP'] == 6:
            nelat = 90
            swlon = -180
            nelon = 180
        return (swlon, swlat, nelon, nelat)

    def get_tz(self, method='longitude'):
        """
        Return the timezone.

        Arguments
        ---------
        method : str
            Currently only supports 'longitude', but more to come.

        Returns
        -------
        tz : xr.DataArray
            time zone as decimal hours since 0Z
        """
        if method != 'longitude':
            raise ValueError('only longitude is supported at this time')
        lon, lat = self.get_lonlat()
        tz = lon / 15
        tz.name = 'utcoffset'
        return tz

    def get_lonlat(self, how='centroid'):
        """
        Return the xarray.DataArrays for longitude and latitude.

        Arguments
        ---------
        how : str
            Currently supports centroid, upper_left, upper_right, lower_left,
            and lower_right

        Returns
        -------
        lon, lat : xr.DataArray
            time zone as decimal hours since 0Z
        """
        import numpy as np
        import xarray as xr
        _opts = [
            'centroid',
            'upper_left', 'upper_right', 'lower_left', 'lower_right'
        ]
        if how not in _opts:
            raise ValueError(f'only {_opts} are supported at this time')
        x = self._obj['COL'].values
        y = self._obj['ROW'].values
        if how.startswith('upper'):
            y = y + 0.5
        elif how.startswith('lower'):
            y = y - 0.5
        if how.endswith('right'):
            y = y + 0.5
        elif how.endswith('left'):
            y = y - 0.5
        X, Y = np.meshgrid(x, y)
        lon, lat = self.proj(X, Y, inverse=True)
        lon = xr.DataArray(lon, name='lon', dims=('ROW', 'COL'))
        lon.attrs.update(
            long_name='longitude', units='degrees_east', description=how
        )
        lat = xr.DataArray(lat, name='lat', dims=('ROW', 'COL'))
        lat.attrs.update(
            long_name='latitude', units='degrees_north', description=how
        )
        return lon, lat

    def as_grid(self, other):
        """
        Convert self ROW/COL coordinates from self to ROW/COL coordinates
        from other. This requires that they be a consistent GDTYP with the
        same P_ALP, P_BET, P_GAM, XCENT, YCENT parameters. Very useful for
        plotting on the same grid. Note that XCELL and YCELL will be updated
        to the target grid.

        Arguments
        ---------
        other : xarray.Dataset
            Must be a CMAQ-like object.

        Returns
        -------
        out : xarray.Dataset
            Dataset with CMAQ grid properties from other and data values from
            self object.
        """
        for key in _prjattrkeys:
            assert self._obj.attrs[key] == other.attrs[key]

        me = self._obj
        out = self._obj.copy()
        out.coords['COL'] = (
            me.coords['COL'] * me.XCELL + me.XORIG - other.XORIG
        ) / other.XCELL
        out.coords['ROW'] = (
            me.coords['ROW'] * me.YCELL + me.YORIG - other.YORIG
        ) / other.YCELL
        for key in _gdattrkeys:
            if key in other.attrs:
                out.attrs[key] = other.attrs[key]
        if 'crs' in other.attrs:
            out.attrs['crs'] = other.attrs['crs']

        return out

    def sample_at(self, other, method='nearest'):
        """
        Create an object like other with contents of this object.

        Arguments
        ---------
        other : xarray.Dataset
            Must be a CMAQ-like object.
        method : str
            Passed to sel method of self object.

        Returns
        -------
        out : xarray.Dataset
            Dataset with CMAQ grid properties from other and data values from
            self object.
        """
        olon, olat = other.csp.get_lonlat()
        oX, oY = self.proj(olon, olat)
        cidx = xr.DataArray(oX, dims=('ROW', 'COL'))
        ridx = xr.DataArray(oY, dims=('ROW', 'COL'))
        out = self._obj.sel(ROW=ridx, COL=cidx, method=method)
        out.coords['ROW'] = other['ROW']
        out.coords['COL'] = other['COL']
        for key in _gdattrkeys + _prjattrkeys:
            if key in other.attrs:
                out.attrs[key] = other.attrs[key]
        if 'crs' in other.attrs:
            out.attrs['crs'] = other.attrs['crs']
        return out

    def get_lst(self, times=None, method='longitude'):
        """
        Calculate LST from times in UTC using method.

        Arguments
        ---------
        times : array-like
            Times in UTC, otherwise, times will be read from TSTEP coordinate
            variable.
        method : str
            Method supported by get_tz

        Returns
        -------
        lst_hour : xr.DataArray
            Times in hours using LST offset from UTC.
        """
        import numpy as np
        import xarray as xr
        if times is None:
            times = self._obj['TSTEP']

        tz = self.get_tz()
        if isinstance(times, xr.DataArray):
            utc_hour = (
                times.dt.hour + times.dt.minute / 60. + times.dt.second / 3600.
            )
        else:
            utc_hour = np.array([
                time.hour + time.minute / 60 + time.second / 3600
                for time in times
            ])
        utc_hour = xr.DataArray(
            utc_hour,
            dims=('TSTEP',)
        )
        lst_hour = (tz + utc_hour).transpose('TSTEP', 'ROW', 'COL') % 24
        return lst_hour

    def is_overpass(self, times=None, method='longitude', satellite=None):
        """
        Identify if times UTC are consistent with an overpass of satellite.

        Arguments
        ---------
        times : array-like
            Times in UTC, otherwise, times will be read from TSTEP coordinate
            variable.
        method : str
            Method supported by get_tz
        satellite : None or str or dict
            If None, then all satellites in known_overpasstimes are processed.
            If str, the one satellite in known_overpasstimes is processed.
            If dict, then keys are satellites and values are overpass times.

        Returns
        -------
        lst_hour : xr.DataArray
            Times in hours using LST offset from UTC.
        """
        import xarray as xr
        LST = self.get_lst(times=times, method=method)
        if satellite is None:
            # Overpass in UTC space
            overpasstimes = known_overpasstimes
        else:
            if isinstance(satellite, dict):
                overpasstimes = satellite
            elif isinstance(satellite, str):
                overpasstimes = {satellite: known_overpasstimes[satellite]}
            else:
                st = type(satellite)
                msg = f'satellite must be dict, int, float, or str; got {st}'
                raise TypeError(msg)
        isoverpass = {
            key: ((LST >= (midh - 1)) & (LST <= (midh + 1)))
            for key, midh in overpasstimes.items()
        }
        return xr.Dataset(isoverpass)

    def mean_overpass(self, satellite, method='longitude', times=None):
        """
        Arguments
        ---------
        satellite: str
            Satellite to use as overpass
        method: str
            Method for converting UTC times to LST
        times: None or array-like
            Times in UTC

        Returns
        -------
        ovpf : xr.Dataset
            Average of all data at times within 1 hour plus or minus of the
            overpass time.
        """
        import xarray as xr
        inputf = self._obj
        isoverpass = self.is_overpass(
            times, method=method, satellite=satellite
        )[satellite]
        keys = [
            key for key, var in inputf.variables.items()
            if var.dims == ('TSTEP', 'LAY', 'ROW', 'COL')
        ]
        if isinstance(inputf, xr.Dataset):
            output = inputf[keys].where(isoverpass).mean('TSTEP')
            for key in keys:
                output[key].attrs.update(inputf[key].attrs)
            output.attrs.update(inputf.attrs)
        else:
            output = xr.Dataset({
                key: xr.DataArray(
                    var, dims=var.dimensions, attrs=var.getncatts()
                ).where(isoverpass).mean('TSTEP')
                for key, var in inputf.variables.items()
                if key in keys
            })
            output.attrs.update(inputf.getncatts())
        output.coords['TSTEP'] = inputf['TSTEP'].isel(TSTEP=0)
        return output

    def mole_per_m2(self, metf=None, add=True):
        """
        Arguments
        ---------
        metf : xr.Dataset
            File must have layer top heights and dry-density (preferred) or
            both pressure and temperature. If using pressure/temperature,
            specific humidity is optionally used to correct density to dry
            density. See notes for supported variable names and units.
        add : bool
            If True, add MOL_PER_M2 as a variable to self.

        Returns
        -------
        MOL_PER_M2 : xr.DataArray

        Notes
        -----
        CMAQ and CAMx variable names are supported, and units are assumed to be
        consistent with the data source. Variable names and assumed units in
        parentheses below:
        - layer top heights: ZF (m), z (m)
        - dry-density: DENS (kg/m3)
        - pressure: PRES (Pa), pressure (mb)
        - temperature: TEMP (K), temperature (K)
        - specific humidity: Q (g-h2o/kg-air), humidity (ppm)'
        """
        import warnings
        # copied from https://github.com/USEPA/CMAQ/blob/main/
        # CCTM/src/ICL/fixed/const/CONST.EXT
        R = 8.314459848
        MWAIR = 0.0289628
        MWH2O = 0.01801528

        if metf is None:
            metf = self._obj
        kerr = KeyError(
            'File must have layer heights and dry-density or both pressure'
            ' and temperature. See doc string for acceptable variable names'
        )
        if 'ZF' in metf.variables:
            ZF = metf['ZF']
        elif 'z' in metf.variables:
            ZF = metf['z']
        else:
            raise kerr

        # Layer 1 and the difference above it.
        DZ = xr.concat([
            ZF.isel(LAY=slice(None, 1)), ZF.diff('LAY', n=1)
        ], dim='LAY')
        DZ.attrs.update(ZF.attrs)
        DZ.attrs['long_name'] = 'DZ'.ljust(16)
        DZ.attrs['var_desc'] = 'diff(ZF)'.ljust(80)

        if 'DENS' in metf.variables:
            # dens is dry-density
            MOL_PER_M2 = metf['DENS'] / MWAIR * DZ
        else:
            # use temp/pres to calculate density and, if available,
            # specific humidity to correct to dry-density
            if (
                'PRES' in metf.variables and 'TEMP' in metf.variables
            ):
                P = metf['PRES']
                T = metf['TEMP']
            elif (
                'pressure' in metf.variables
                and 'temperature' in metf.variables
            ):
                P = metf['pressure'] * 100.
                T = metf['temperature']
            else:
                raise kerr

            if 'Q' in metf.variables:
                # Q = gH2O/kgAir
                MOLH2O_PER_MOLAIR = metf['Q'] * 1000 / MWH2O * MWAIR
            elif 'humidity' in metf.variables:
                # Q = ppm
                MOLH2O_PER_MOLAIR = metf['humidity'] * 1e-6
            else:
                warnings.warn('Using wet mole density')
                MOLH2O_PER_MOLAIR = 0

            MOL_PER_M2 = P / R / T * DZ * (1 - MOLH2O_PER_MOLAIR)

        MOL_PER_M2.attrs.update(dict(
            long_name='MOL_PER_M2'.ljust(16),
            var_desc='air areal density'.ljust(80),
            units='mole/m**2'.ljust(16)
        ))
        if add:
            self._obj['MOL_PER_M2'] = MOL_PER_M2

        return MOL_PER_M2

    def apply_ak(self, key, ak):
        """
        Apply averaging kernel to variable identified by key.

        Arguments
        ---------
        key : str
            Variable key to apply averaging kernel to.
        ak : xr.DataArray
            Averaging kernel.

        Returns
        -------
        out : xr.DataArray
            Output of KEY * AK).sum(LAY)
        """
        pcd = self._obj[key]
        validak = ~ak.isnull()
        validcell = validak.any('LAY')
        out = (pcd * ak).sum('LAY').where(validcell)
        out.attrs.update(pcd.attrs)
        return out
