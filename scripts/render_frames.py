from paraview.simple import *
import os

import paraview
paraview.options.offscreen = True


PVD_FILE = "../runs/rayleigh_benard/rayleigh_benard.pvd"
OUTPUT_DIR = "../runs/rayleigh_benard_imgs/"
MAGNITUDE = "Density"
RESOLUTION = [1080, 1920]

if not os.path.exists(OUTPUT_DIR):
    os.makedirs(OUTPUT_DIR)

print(f"Loading file: {PVD_FILE}")
reader = PVDReader(registrationName='CFD_Data', FileName=PVD_FILE)
reader.UpdatePipeline()

renderView = GetActiveViewOrCreate('RenderView')
renderView.InteractionMode = '2D'
renderView.CameraPosition = [0.5, -2.5, 0.5]
renderView.CameraFocalPoint = [0.5, 0.025, 0.5]
renderView.CameraViewUp = [0.0, 0.0, 1.0]
renderView.CameraParallelScale = 0.5
renderView.OrientationAxesVisibility = 0
renderView.ViewSize = RESOLUTION

display = Show(reader, renderView)
ColorBy(display, ('CELLS', MAGNITUDE)) 

display.SetScalarBarVisibility(renderView, True)

colorMap = GetColorTransferFunction(MAGNITUDE)
scalarBar = GetScalarBar(colorMap, renderView)

scalarBar.TitleFontSize = 30  
scalarBar.LabelFontSize = 24 
scalarBar.ScalarBarThickness = 24 
scalarBar.Orientation = 'Horizontal'
scalarBar.WindowLocation = 'Any Location'
scalarBar.Position = [0.2, 0.15]
scalarBar.ScalarBarLength = 0.6 

annotateTime = AnnotateTimeFilter(registrationName='TimeLabel', Input=reader)
annotateTime.Format = 'Time: {time:.2f} s'
timeDisplay = Show(annotateTime, renderView)
timeDisplay.WindowLocation = 'Any Location'
timeDisplay.Justification = 'Center'
timeDisplay.Position = [0.42 , 0.73]
timeDisplay.FontSize = 32 


titleText = Text(registrationName='MainTitle')
titleText.Text = 'Rayleigh-Bénard Convection'
titleDisplay = Show(titleText, renderView)
titleDisplay.FontSize = 45
titleDisplay.Color = [1.0, 1.0, 1.0]
titleDisplay.WindowLocation = 'Any Location'
titleDisplay.Justification = 'Center'
titleDisplay.Position = [0.25, 0.9]

time_steps = reader.TimestepValues
scene = GetAnimationScene()

print(f"Found {len(time_steps)} time steps. Generating frames...")

for i, t in enumerate(time_steps):
    scene.AnimationTime = t
    Render()
    
    filename = os.path.join(OUTPUT_DIR, f"frame_{i:04d}.png")
    
    SaveScreenshot(filename, renderView, ImageResolution=RESOLUTION)
    print(f"Saved: {filename}")

print("Finished frame extraction.")