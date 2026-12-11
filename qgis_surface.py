"""Өндрийн загварыг QGIS Processing болон WhiteboxTools-оор харьцуулна."""
import csv
import os
import shutil
import subprocess
import sys
from pathlib import Path
from tempfile import mkdtemp
import numpy as np
from osgeo import gdal,osr
from qgis.core import QgsProject,QgsRasterLayer,QgsVectorLayer,QgsApplication
import processing

root = Path(__file__).resolve().parent
sys.path.insert(0,str(root))
from surface_algorithms import DEM,CELL,slope,aspect,hillshade,flow_direction,flow_accumulation

out = Path(mkdtemp(prefix="lab9-",dir=root))
source = str(out/"dem.tif")
ds = gdal.GetDriverByName("GTiff").Create(source,5,5,1,gdal.GDT_Float32)
crs = osr.SpatialReference()
crs.ImportFromEPSG(32648)
ds.SetProjection(crs.ExportToWkt())
ds.SetGeoTransform((650000,CELL,0,5305050,0,-CELL))
ds.GetRasterBand(1).WriteArray(np.asarray(DEM))
ds = None


def run(alg,name,**args):
    dest = str(out/name)
    processing.run(alg,dict(args,OUTPUT=dest))
    return dest


def values(path):
    ds = gdal.Open(str(path))
    return ds.ReadAsArray()


def add(path,name):
    layer = QgsRasterLayer(str(path),name) if str(path).endswith(".tif") else QgsVectorLayer(str(path),name,"ogr")
    if not layer.isValid():
        raise RuntimeError(path)
    QgsProject.instance().addMapLayer(layer)


add(source,"Өндөр (м)")
rows = []
for name,method,params in [
        ("slope",slope(DEM,2,2,CELL)[1],{}),
        ("aspect",aspect(DEM,2,2,CELL),{}),
        ("hillshade",hillshade(DEM,2,2,CELL),{"AZIMUTH":315,"V_ANGLE":45})]:
    dest = run("native:"+name,name+".tif",INPUT=source,Z_FACTOR=1,**params)
    actual = float(values(dest)[2,2])
    rows.append((name,method,actual,actual-method))
    add(dest,name)

contours = run("gdal:contour","contours.gpkg",INPUT=source,BAND=1,INTERVAL=2,FIELD_NAME="elev")
add(contours,"2 м тутмын хаяалбар")
points = run("native:pixelstopoints","points.gpkg",INPUT_RASTER=source,RASTER_BAND=1,FIELD_NAME="height")
pts = QgsVectorLayer(points,"Өндрийн цэг","ogr")
field = pts.fields().indexFromName("height")
tin_alg = next((a for a in ("qgis:tininterpolation","native:tininterpolation")
                if QgsApplication.processingRegistry().algorithmById(a)),None)
if not tin_alg or field < 0:
    raise RuntimeError("TIN interpolation болон өндрийн талбарыг шалгана уу.")
tin = run(tin_alg,"tin.tif",INTERPOLATION_DATA=f"{points}::~::0::~::{field}::~::0",
          METHOD=0,EXTENT="650000,650050,5305000,5305050 [EPSG:32648]",PIXEL_SIZE=CELL)
diff = run("gdal:rastercalculator","tin_minus_dem.tif",INPUT_A=tin,BAND_A=1,INPUT_B=source,
           BAND_B=1,FORMULA="A-B",RTYPE=5,NO_DATA=-9999)
add(tin,"TIN-ээс сэргээсэн өндөр")
add(diff,"TIN − DEM (м)")
delta = values(diff)
valid = delta[delta != -9999]
print("TIN харьцуулсан нүд:",valid.size,"Их абсолют зөрүү (м):",max(abs(valid)) if valid.size else None)

fd = flow_direction(DEM,CELL)
acc = flow_accumulation(fd)
exe = os.environ.get("WHITEBOX_EXE") or shutil.which("whitebox_tools")
if exe:
    for tool,args in [("FillDepressions",["--dem=dem.tif","--output=filled.tif"]),
                      ("D8Pointer",["--dem=filled.tif","--output=pointer.tif","--esri_pntr"]),
                      ("D8FlowAccumulation",["--input=pointer.tif","--output=acc.tif","--pntr","--esri_pntr","--out_type=cells"])]:
        subprocess.run([exe,"-r="+tool,"--wd="+str(out),*args],check=True)
    ptr = values(out/"pointer.tif")
    total = values(out/"acc.tif")
    for r in range(5):
        for c in range(5):
            rows.append((f"D8[{r},{c}]",fd[r][c],ptr[r,c],int(ptr[r,c])-fd[r][c]))
            # Whitebox тоолохдоо тухайн нүдийг өөрийг нь оруулдаг.
            rows.append((f"Урсац[{r},{c}]",acc[r][c],total[r,c]-1,total[r,c]-1-acc[r][c]))
    add(out/"pointer.tif","D8 чиглэл")
    add(out/"acc.tif","Урсацын хуримтлал")
else:
    print("WhiteboxTools алгасав. WHITEBOX_EXE-д whitebox_tools.exe-ийн замыг тохируулна уу.")
with (out/"comparison.csv").open("w",newline="",encoding="utf-8-sig") as stream:
    writer = csv.writer(stream)
    writer.writerow(["Үзүүлэлт","Python","QGIS / Whitebox","Зөрүү"])
    writer.writerows(rows)
print("Төв нүд:",rows[:3],"Үр дүн:",out)
