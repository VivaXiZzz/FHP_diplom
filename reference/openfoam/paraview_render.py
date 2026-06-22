import os
import sys

from paraview.simple import (
    OpenFOAMReader, Show, Hide, GetActiveView, GetActiveViewOrCreate,
    Render, SaveScreenshot, ColorBy, GetColorTransferFunction,
    GetScalarBar, ResetCamera, GetAnimationScene, ComputeDerivatives,
    StreamTracer, Calculator, Slice, GetDisplayProperties
)

CASE_DIR = os.path.dirname(os.path.abspath(__file__))
CASE_FILE = os.path.join(CASE_DIR, "case.foam")
if not os.path.exists(CASE_FILE):
    with open(CASE_FILE, "w") as f:
        f.write("")

reader = OpenFOAMReader(FileName=CASE_FILE)
reader.MeshRegions = ['internalMesh']
reader.CellArrays = ['U', 'p']

scene = GetAnimationScene()
scene.UpdateAnimationUsingDataTimeSteps()
scene.GoToLast()

view = GetActiveViewOrCreate('RenderView')
view.ViewSize = [1600, 600]
view.Background = [1.0, 1.0, 1.0]
view.UseColorPaletteForBackground = 0
view.OrientationAxesVisibility = 0

display = Show(reader, view)
ColorBy(display, ('CELLS', 'U', 'Magnitude'))
display.RescaleTransferFunctionToDataRange(True, False)

u_lut = GetColorTransferFunction('U')
u_lut.ApplyPreset('Cool to Warm', True)
u_lut.RescaleTransferFunction(0.0, 1.6)

sb = GetScalarBar(u_lut, view)
sb.Title = '|U| (m/s)'
sb.ComponentTitle = ''

ResetCamera()
view.CameraParallelProjection = 1
view.CameraPosition    = [1.1, 0.205, 5.0]
view.CameraFocalPoint  = [1.1, 0.205, 0.0]
view.CameraViewUp      = [0.0, 1.0, 0.0]
view.CameraParallelScale = 0.32

Render()
SaveScreenshot(os.path.join(CASE_DIR, "flow_umag.png"), view,
               ImageResolution=[1600, 600])
print(f"Saved flow_umag.png")

Hide(reader, view)

deriv = ComputeDerivatives(Input=reader)
deriv.Scalars = ['POINTS', 'p']
deriv.Vectors = ['POINTS', 'U']
deriv.OutputVectorType = 'Vorticity'

calc = Calculator(Input=deriv)
calc.ResultArrayName = 'vortZ'
calc.Function = 'Vorticity_Z'
calc.AttributeType = 'Cell Data'

disp2 = Show(calc, view)
ColorBy(disp2, ('CELLS', 'vortZ'))
disp2.RescaleTransferFunctionToDataRange(True, False)

vz_lut = GetColorTransferFunction('vortZ')
vz_lut.ApplyPreset('Cool to Warm', True)
vz_lut.RescaleTransferFunction(-30.0, 30.0)

Render()
SaveScreenshot(os.path.join(CASE_DIR, "flow_vorticity.png"), view,
               ImageResolution=[1600, 600])
print(f"Saved flow_vorticity.png")
print("DONE")
