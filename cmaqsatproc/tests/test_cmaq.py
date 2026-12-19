from .. import cmaq


def test_cmaqgrid():
    import numpy as np
    cg = cmaq.open_griddesc(gdpath=None, GDNAM='108US3')
    bbox = cg.csp.bbox()
    assert (np.allclose(
        bbox,
        (
            -145.769499654764, 10.529366393866985,
            -40.46308679254433, 63.835501598090225
        )
    ))


def test_cmaqgrid_geodf():
    cg = cmaq.open_griddesc(gdpath=None, GDNAM='108US3')
    gdf = cg.csp.geodf
    assert (gdf.shape == (3000, 1))
    wkt = gdf.loc(axis=0)[0.5, 0.5].geometry.wkt
    assert (wkt == 'POLYGON ((1 0, 1 1, 0 1, 0 0, 1 0))')
    wkt = gdf.loc(axis=0)[49.5, 59.5].geometry.wkt
    assert (wkt == 'POLYGON ((60 49, 60 50, 59 50, 59 49, 60 49))')


def test_cmaqgrid_custom():
    # testing robustness to comments
    griddesc_txt = """' '
'LATLON'! commment
  1  0.0 0.0 0.0 0.0 0.0  ! comment
'POLSTE_HEMI'
  6         1.000        45.000       -98.000       -98.000        90.000
'LamCon_40N_97W'
  2        33.000        45.000       -97.000       -97.000        40.000
' '
"US_1deg"  ! shouldn't exist, but works
'LATLON'              -140.00        20.0      1.0      1.0   90   40 1
'1188NHEMI2'
'POLSTE_HEMI'     -10098000.0 -10098000.0 1188000. 1188000.   17   17 1
'324US1 ' ! also shouldn't exist, but works
'LamCon_40N_97W'   -2556000.0  -1728000.0 324000.0 324000.0   17   12 1
' '"""
    for GDNAM in ['US_1deg', '1188NHEMI2', '324US1']:
        cmaq.open_griddesc(gdpath=griddesc_txt, GDNAM=GDNAM)
    try:
        cmaq.open_griddesc(gdpath=griddesc_txt, GDNAM='os.system')
        raise KeyError('should have failed reading unknown GDNAM')
    except Exception:  # should be KeyError, but any fail is fine
        pass
