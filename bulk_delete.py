import os
import shutil

from matplotlib import pyplot as plt

from matplotlib.widgets import Button
import matplotlib.image as mpimg


directories = [x[0] for x in os.walk('numbered_jobs')]
for folder in directories:
    if len(folder.split('\\')) == 4:
        img = img = mpimg.imread(f'{folder}\\input.png')

        # Display the image
        plt.imshow(img)
        
        def delete(_):
            shutil.rmtree(folder)
        
        axes = plt.axes([0.81, 0.000001, 0.1, 0.075])
        bnext = Button(axes, 'Delete')
        bnext.on_clicked(delete)
        
        plt.show()