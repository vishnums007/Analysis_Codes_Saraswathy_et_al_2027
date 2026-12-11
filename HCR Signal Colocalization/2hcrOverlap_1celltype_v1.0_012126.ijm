//This program helps you quantify twos HCR in a celltype so that you
//can understand the correlation between their expression in a single cell.
//This script only works on orthogonal projections (e.g. files ending with "_3D"). So use z-stacks.

//setting parameters to measure
run("Set Measurements...", "area mean min centroid integrated limit display redirect=None decimal=3");

//setting background and foreground color black
run("Color Picker...");
setForegroundColor(0, 0, 0);
setBackgroundColor(0, 0, 0);


//get the directory info and open the image and get it's info
dir = getDirectory("Select the folder containing the images you want to analyze.");
//Get a list of the images to analyze
list=newArray(0);
files = getFileList(dir);
for(i=0;i<files.length;i++){
	if(endsWith(files[i],".czi")){
		list=Array.concat(list,files[i]);
	}
}

dir2 = dir + "2HCR Quantification files";
File.makeDirectory(dir2);
dir2 = dir2 + "/";

dir3 = dir2 + "Celltype Outline";
File.makeDirectory(dir3);
dir3 = dir3 + "/";

setBatchMode(false);
//collect channel information of the images
		names=newArray(3);
		Dialog.create("");
		Dialog.addMessage("Enter the channel number for each staining in your images:");
		Dialog.addString("Nuclei chanel #", "");
		Dialog.addString("HCR type 1 chanel #", "");
		Dialog.addString("HCR type 2 chanel #", "");
		//Dialog.addString("Background chanel #", "");
		Dialog.addString("celltype specific chanel #", "");
		Dialog.show();
		for (i=0;i<4;i++){
			names[i]=Dialog.getString();
		}
		
		//assigning channel information
		nuclei_channel= "C"+names[0]+"-";
		hcr1_channel= "C"+names[1]+"-";
		hcr2_channel= "C"+names[2]+"-";
		overlay_channel="C"+names[3]+"-";
		
		//start analysis
		for(i=0;i<list.length;i++){
			//Open next image in series
				roiManager("reset");
				filename=dir+list[i];
				open(filename);
				//run("Bio-Formats", "open=filename autoscale color_mode=Default rois_import=[ROI manager] view=Hyperstack stack_order=XYCZT");
				title=getTitle();
				nuclei = nuclei_channel+title;
				hcr1= hcr1_channel+title;
				hcr2= hcr2_channel+title;
				overlay =overlay_channel+title;
				split_title=split(title, ".");
				
				run("Split Channels");
				selectWindow(nuclei);
				setTool("polygon");
				waitForUser("Draw a polygon around the area you want to analyze and press OK.\n(Note: The ROI can be drawn on any channel)");
				
				selectWindow(hcr1);
				run("Restore Selection");
				setBackgroundColor(0, 0, 0);
				run("Clear Outside");
				run("Select None");
				
				selectWindow(hcr2);
				run("Restore Selection");
				setBackgroundColor(0, 0, 0);
				run("Clear Outside");
				run("Select None");
				
				selectWindow(overlay);
				run("Restore Selection");
				setBackgroundColor(0, 0, 0);
				run("Clear Outside");
				run("Select None");
				
				
				selectWindow(overlay);
				run("Threshold...");
				setAutoThreshold("Default dark no-reset");
				waitForUser("Set the desired threshold for you hcr signal and press OK.");
				min=0;
				max=0;
				getThreshold(min, max);
				run("Analyze Particles...", "size=50.00-Infinity show=Outlines display exclude add");
				Drawing_name="Drawing of "+overlay;
				selectImage(Drawing_name);
				saveAs("Tiff", dir3+Drawing_name);
				selectWindow(hcr1);
				roiManager("Show All");
				roiManager("multi-measure one append");
				selectWindow(hcr2);
				roiManager("Show All");
				roiManager("multi-measure one append");
				run("Close");
				run("Close All");
				
		}
saveAs("Results", dir2+"Quantification_summary.csv");
run("Clear Results");
run("Close All");
		
		
		
		
		
		
		
		
		