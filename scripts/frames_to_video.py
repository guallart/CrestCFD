import cv2
import os
import glob

FRAMES_DIR = "../runs/kelvin_helmholtz_imgs/"
VIDEO_NAME = "../runs/kelvin_helmholtz_imgs/kelvin_helmholtz.mp4"
FPS = 24

search_path = os.path.join(FRAMES_DIR, "*.png")
images = sorted(glob.glob(search_path))

if not images:
    print(f"Error: Could not find the images on the directory '{FRAMES_DIR}'")
    exit()

first_frame = cv2.imread(images[0])
height, width, layers = first_frame.shape

print(f"Generating video with {FPS} FPS and resolution {width}x{height}...")

fourcc = cv2.VideoWriter_fourcc(*"mp4v")
video = cv2.VideoWriter(VIDEO_NAME, fourcc, FPS, (width, height))

for i, image_path in enumerate(images):
    img = cv2.imread(image_path)
    video.write(img)
    
    if i % 10 == 0:
        print(f"Processing frame {i}/{len(images)}")

cv2.destroyAllWindows()
video.release()

print(f"Video saved as {VIDEO_NAME}")