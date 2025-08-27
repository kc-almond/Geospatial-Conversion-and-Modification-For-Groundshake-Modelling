"""
To build exe use this command, You will always encounter the issue of the app not able to locate proj.db
Remove the "^" and make it one line on terminal

pyinstaller --onefile --windowed --icon=Kiddo.ico --name=Resampling_App --add-data
^ "D:\02 KCA\02 Project 4\04 Codes\Batch_Resampling\Resampling_app_proj\.venv\Lib\site-packages\pyproj\proj_dir\share\proj;proj"
^--hidden-import=rasterio._io --hidden-import=rasterio._base --hidden-import=rasterio._warp
^--hidden-import=rasterio._features --hidden-import=rasterio._drivers --hidden-import=rasterio._err
^--hidden-import=rasterio.dtypes --hidden-import=rasterio.enums --hidden-import=rasterio.transform
^--hidden-import=rasterio.sample --hidden-import=rasterio.vrt --hidden-import=scipy._lib._ccallback
^--hidden-import=scipy._lib._uarray --hidden-import=scipy.spatial._ckdtree
^--hidden-import=scipy.spatial._qhull --hidden-import=scipy.spatial.transform._rotation_groups
^--hidden-import=scipy.linalg.cython_lapack --hidden-import=scipy.linalg.cython_blas
^--hidden-import=scipy.special._ufuncs_cxx Resampling_App.py

Notes:
    - Process Flowcomprises
     Start -> Replaces NoData with 0 -> Interpolates raw raster -> Resample -> Clips -> Save -> End
    - This is now fitted for GS models
    - This is the ideal version and stable

"""

import os
import rasterio
import time
import threading
import sys
import pyproj
import geopandas as gpd
import numpy as np
from datetime import datetime
from rasterio.mask import mask
from rasterio.warp import calculate_default_transform, reproject, Resampling as WarpResampling
from rasterio.features import geometry_mask
from shapely.geometry import mapping
import tkinter as tk
import tkinter.ttk as ttk
from tkinter import filedialog, messagebox, scrolledtext

#Retain this code block, this will help in resolving the not locating proj.db issue
if getattr(sys, 'frozen', False):
    proj_path = os.path.join(sys._MEIPASS, "proj")
    if os.path.exists(os.path.join(proj_path, "proj.db")):
        os.environ["PROJ_DATA"] = proj_path  # optional but helps rasterio too
        pyproj.datadir.set_data_dir(proj_path)
        print(f"✅ Using PROJ from: {proj_path}")
    else:
        print("❌ proj.db not found in expected location")

class RasterResamplingGUI:
    def __init__(self, root):
        self.root = root
        self.root.title("Raster Resampling Tool")
        self.root.geometry("800x950")  # Larger window to accommodate progress screen
        self.root.configure(bg='#f0f0f0')

        # Variables
        self.input_files = []
        self.output_folder = tk.StringVar()
        self.target_resolution = tk.StringVar(value="0.0000468214867138421")
        self.compression_type = tk.StringVar(value="lzw")
        self.resampling_method = tk.StringVar(value="bilinear")
        self.boundary_shapefile = tk.StringVar()
        self.is_processing = False
        self.processing_thread = None
        self.theme_mode = "light"  # Track current theme

        self.create_widgets()
        self.center_window()
        self.initialize_progress_screen()

    def center_window(self):
        self.root.update_idletasks()
        width = self.root.winfo_width()
        height = self.root.winfo_height()
        x = (self.root.winfo_screenwidth() // 2) - (width // 2)
        y = (self.root.winfo_screenheight() // 2) - (height // 2)
        self.root.geometry(f'{width}x{height}+{x}+{y}')

    def create_widgets(self):
        # Main container
        main_frame = tk.Frame(self.root, bg='#f0f0f0', padx=10, pady=10)
        main_frame.grid(row=0, column=0, sticky=(tk.W, tk.E, tk.N, tk.S))

        # Configure grid weights
        self.root.columnconfigure(0, weight=1)
        self.root.rowconfigure(0, weight=1)
        main_frame.columnconfigure(1, weight=1)

        # Title
        title_label = tk.Label(main_frame, text="Raster Resampling Tool",
                               font=("Arial", 16, "bold"), bg='#f0f0f0')
        title_label.grid(row=0, column=0, columnspan=3, pady=(0, 20))

        cred_label = tk.Label(main_frame, text="by ACER-GS",
                              font=('Arial', 9, 'italic'), bg='#f0f0f0')
        cred_label.grid(row=0, column=2, columnspan=1, pady=(0, 20))

        #cred_label = tk.Label(main_frame, text="by ᜃᜒᜇᜓ K. Almoneda",
        #                      font=('Arial', 9, 'italic'), bg='#f0f0f0')
        #cred_label.grid(row=0, column=2, columnspan=1, pady=(0, 20))

        # Input folder selection
        tk.Label(main_frame, text="Input Files:", bg='#f0f0f0').grid(row=1, column=0, sticky=tk.NW, pady=5)
        self.input_listbox = tk.Listbox(main_frame, height=5, width=50, selectmode=tk.BROWSE)
        self.input_listbox.grid(row=1, column=1, sticky=(tk.W, tk.E), pady=5, padx=(5, 5))

        # Buttons to add/clear files
        file_button_frame = tk.Frame(main_frame, bg='#f0f0f0')
        file_button_frame.grid(row=1, column=2, sticky=tk.NW)
        ttk.Button(file_button_frame, text="Add Files", command=self.add_input_files, width=10).pack(pady=2)
        ttk.Button(file_button_frame, text="Clear Files", command=self.clear_input_files, width=10).pack(pady=2)

        # Output folder selection
        tk.Label(main_frame, text="Output Folder:", bg='#f0f0f0').grid(row=2, column=0, sticky=tk.W, pady=5)
        ttk.Entry(main_frame, textvariable=self.output_folder, width=50).grid(row=2, column=1, sticky=(tk.W, tk.E),
                                                                             pady=5, padx=(5, 5))
        ttk.Button(main_frame, text="Browse", command=self.browse_output_folder, width=10).grid(row=2, column=2, pady=5)

        # Shapefile selection
        tk.Label(main_frame, text="Boundary:", bg='#f0f0f0').grid(row=3, column=0, sticky=tk.W, pady=5)
        ttk.Entry(main_frame, textvariable=self.boundary_shapefile, width=50).grid(row=3, column=1, sticky=(tk.W, tk.E),
                                                                                   pady=5, padx=(5, 5))
        ttk.Button(main_frame, text="Browse", command=self.browse_shapefile, width=10).grid(row=3, column=2, pady=5)

        # Settings frame
        settings_frame = tk.LabelFrame(main_frame, text="Resampling Settings", bg='#f0f0f0', padx=10, pady=10)
        settings_frame.grid(row=4, column=0, columnspan=3, sticky=(tk.W, tk.E), pady=10)
        settings_frame.columnconfigure(1, weight=1)

        # Target resolution
        tk.Label(settings_frame, text="Target Resolution (meters):", bg='#f0f0f0').grid(row=0, column=0, sticky=tk.W, pady=5)
        resolution_entry = tk.Entry(settings_frame, textvariable=self.target_resolution, width=20)
        resolution_entry.grid(row=0, column=1, sticky=tk.W, pady=5, padx=(5, 0))

        # Resampling method
        tk.Label(settings_frame, text="Resampling Method:", bg='#f0f0f0').grid(row=1, column=0, sticky=tk.W, pady=5)

        # Create a frame for the resampling method selection
        resampling_combo = ttk.Combobox(settings_frame, textvariable=self.resampling_method, width=12)
        resampling_combo['values'] = ("nearest", "bilinear", "cubic", "cubic_spline", "lanczos", "average")
        resampling_combo.grid(row=1, column=1, sticky=tk.W, pady=5, padx=(5, 0))

        # Compression type
        tk.Label(settings_frame, text="Compression:", bg='#f0f0f0').grid(row=2, column=0, sticky=tk.W, pady=5)

        # Create a frame for the compression type selection
        compression_combo = ttk.Combobox(settings_frame, textvariable=self.compression_type, width=12)
        compression_combo['values'] = ("none", "lzw", "deflate", "packbits")
        compression_combo.grid(row=2, column=1, sticky=tk.W, pady=5, padx=(5, 0))

        # Progress frame
        progress_frame = tk.LabelFrame(main_frame, text="Progress", bg='#f0f0f0', padx=10, pady=10)
        progress_frame.grid(row=5, column=0, columnspan=3, sticky=(tk.W, tk.E), pady=10)
        progress_frame.columnconfigure(0, weight=1)

        # Progress bar
        self.progress_var = tk.DoubleVar()
        self.progress_bar = tk.Canvas(progress_frame, height=20, bg='white', highlightthickness=1)
        self.progress_bar.grid(row=0, column=0, sticky=(tk.W, tk.E), pady=5)
        self.progress_rect = self.progress_bar.create_rectangle(0, 0, 0, 20, fill='#4CAF50')

        # Progress label
        self.progress_label = tk.Label(progress_frame, text="Ready to process", bg='#f0f0f0')
        self.progress_label.grid(row=1, column=0, sticky=tk.W, pady=5)

        # Buttons frame
        buttons_frame = tk.Frame(main_frame, bg='#f0f0f0')
        buttons_frame.grid(row=6, column=0, columnspan=3, pady=10)

        # Start processing button
        self.start_button = ttk.Button(buttons_frame, text="Start Processing",
                                       command=self.start_processing, width=15)
        self.start_button.grid(row=0, column=0, padx=5)

        # Stop processing button
        self.stop_button = ttk.Button(buttons_frame, text="Stop Processing",
                                      command=self.stop_processing, state="disabled", width=15)
        self.stop_button.grid(row=0, column=1, padx=5)

        # Theme toggle button
        self.theme_button = ttk.Button(buttons_frame, text="Toggle Theme",
                                       command=self.toggle_theme, width=15)
        self.theme_button.grid(row=0, column=2, padx=5)

        # Progress screen frame - permanently visible
        self.progress_screen_frame = tk.LabelFrame(main_frame, text="Processing Progress", bg='#f0f0f0', padx=10, pady=10)
        self.progress_screen_frame.grid(row=7, column=0, columnspan=3, sticky=(tk.W, tk.E, tk.N, tk.S), pady=10)
        self.progress_screen_frame.columnconfigure(0, weight=1)
        self.progress_screen_frame.rowconfigure(1, weight=1)

        # Progress screen widgets
        self.create_progress_screen_widgets()

        # Configure row weights for resizing
        main_frame.rowconfigure(6, weight=1)

        # Initialize variables
        self.log_messages = []
        self.current_file_index = 0
        self.total_files = 0
        self.files_processed = 0
        self.files_with_errors = 0
        self.processing_start_time = None

    def add_input_files(self):
        files = filedialog.askopenfilenames(
            title="Select Raster Files",
            filetypes=[("TIFF files", "*.tif"), ("All files", "*.*")]
        )
        for f in files:
            if f not in self.input_files:
                self.input_files.append(f)
                self.input_listbox.insert(tk.END, os.path.basename(f))

    def clear_input_files(self):
        self.input_files.clear()
        self.input_listbox.delete(0, tk.END)

    def initialize_progress_screen(self):
        """Initialize the progress screen with default values"""
        self.total_files_label.config(text="0")
        self.processed_files_label.config(text="0")
        self.error_files_label.config(text="0")
        self.current_file_label.config(text="Ready to process")
        self.elapsed_time_label.config(text="00:00:00")
        self.remaining_time_label.config(text="--:--:--")
        self.log_text.insert(tk.END, "Ready to start processing...\n")

    def create_progress_screen_widgets(self):
        # File processing summary
        summary_frame = tk.Frame(self.progress_screen_frame, bg='#f0f0f0')
        summary_frame.grid(row=0, column=0, sticky=(tk.W, tk.E), pady=(0, 10))
        summary_frame.columnconfigure(1, weight=1)
        summary_frame.columnconfigure(3, weight=1)
        summary_frame.columnconfigure(5, weight=1)

        tk.Label(summary_frame, text="Total Files:", bg='#f0f0f0').grid(row=0, column=0, sticky=tk.W, padx=(0, 5))
        self.total_files_label = tk.Label(summary_frame, text="0", font=("Arial", 10, "bold"), bg='#f0f0f0')
        self.total_files_label.grid(row=0, column=1, sticky=tk.W)

        tk.Label(summary_frame, text="Processed:", bg='#f0f0f0').grid(row=0, column=2, sticky=tk.W, padx=(20, 5))
        self.processed_files_label = tk.Label(summary_frame, text="0", font=("Arial", 10, "bold"), fg="green", bg='#f0f0f0')
        self.processed_files_label.grid(row=0, column=3, sticky=tk.W)

        tk.Label(summary_frame, text="Errors:", bg='#f0f0f0').grid(row=0, column=4, sticky=tk.W, padx=(20, 5))
        self.error_files_label = tk.Label(summary_frame, text="0", font=("Arial", 10, "bold"), fg="red", bg='#f0f0f0')
        self.error_files_label.grid(row=0, column=5, sticky=tk.W)

        # Current file info
        current_frame = tk.Frame(self.progress_screen_frame, bg='#f0f0f0')
        current_frame.grid(row=1, column=0, sticky=(tk.W, tk.E), pady=(0, 10))
        current_frame.columnconfigure(1, weight=1)

        tk.Label(current_frame, text="Current File:", bg='#f0f0f0').grid(row=0, column=0, sticky=tk.W, padx=(0, 5))
        self.current_file_label = tk.Label(current_frame, text="None", font=("Arial", 9), bg='#f0f0f0')
        self.current_file_label.grid(row=0, column=1, sticky=tk.W)

        # Elapsed time
        tk.Label(current_frame, text="Elapsed Time:", bg='#f0f0f0').grid(row=1, column=0, sticky=tk.W, padx=(0, 5))
        self.elapsed_time_label = tk.Label(current_frame, text="00:00:00", font=("Arial", 9), bg='#f0f0f0')
        self.elapsed_time_label.grid(row=1, column=1, sticky=tk.W)

        # Estimated time remaining
        tk.Label(current_frame, text="Est. Remaining:", bg='#f0f0f0').grid(row=2, column=0, sticky=tk.W, padx=(0, 5))
        self.remaining_time_label = tk.Label(current_frame, text="--:--:--", font=("Arial", 9), bg='#f0f0f0')
        self.remaining_time_label.grid(row=2, column=1, sticky=tk.W)

        # Processing log
        log_frame = tk.LabelFrame(self.progress_screen_frame, text="Processing Log", bg='#f0f0f0', padx=5, pady=5)
        log_frame.grid(row=2, column=0, sticky=(tk.W, tk.E, tk.N, tk.S), pady=(10, 0))
        log_frame.columnconfigure(0, weight=1)
        log_frame.rowconfigure(0, weight=1)

        self.log_text = scrolledtext.ScrolledText(log_frame, height=10, width=70, wrap=tk.WORD)
        self.log_text.grid(row=0, column=0, sticky=(tk.W, tk.E, tk.N, tk.S))

        # Clear log button
        ttk.Button(log_frame, text="Clear Log", command=self.clear_log, width=10).grid(row=1, column=0, pady=5)

    def update_progress_screen(self):
        # Update counters
        self.total_files_label.config(text=str(self.total_files))
        self.processed_files_label.config(text=str(self.files_processed))
        self.error_files_label.config(text=str(self.files_with_errors))

        # Update elapsed time
        if self.processing_start_time:
            elapsed = time.time() - self.processing_start_time
            elapsed_str = self.format_time(elapsed)
            self.elapsed_time_label.config(text=elapsed_str)

            # Calculate estimated remaining time
            if self.files_processed > 0:
                avg_time_per_file = elapsed / self.files_processed
                remaining_files = self.total_files - self.files_processed
                estimated_remaining = avg_time_per_file * remaining_files
                remaining_str = self.format_time(estimated_remaining)
                self.remaining_time_label.config(text=remaining_str)

        # Update progress bar
        if self.total_files > 0:
            progress_percent = (self.files_processed / self.total_files) * 100
            self.update_progress_bar(progress_percent)

    def update_progress_bar(self, percentage):
        """Update the custom progress bar"""
        self.progress_bar.delete("all")
        width = self.progress_bar.winfo_width()
        if width > 1:  # Ensure the widget is drawn
            fill_width = int((percentage / 100) * width)
            self.progress_bar.create_rectangle(0, 0, fill_width, 20, fill='#4CAF50', outline='')
            self.progress_bar.create_rectangle(0, 0, width, 20, fill='', outline='black')

    def format_time(self, seconds):
        hours = int(seconds // 3600)
        minutes = int((seconds % 3600) // 60)
        seconds = int(seconds % 60)
        return f"{hours:02d}:{minutes:02d}:{seconds:02d}"

    def browse_input_folder(self):
        folder = filedialog.askdirectory(title="Select Input Folder")
        if folder:
            self.input_files.set(folder)

    def browse_output_folder(self):
        folder = filedialog.askdirectory(title="Select Output Folder")
        if folder:
            self.output_folder.set(folder)

    def browse_shapefile(self):
        file_path = filedialog.askopenfilename(
            title="Select Boundary Shapefile",
            filetypes=[("Shapefile", "*.shp"), ("All files", "*.*")]
        )
        if file_path:
            self.boundary_shapefile.set(file_path)

    def toggle_theme(self):
        if self.theme_mode == "light":
            self.theme_mode = "dark"
            self.apply_dark_theme()
        else:
            self.theme_mode = "light"
            self.apply_light_theme()

    def apply_dark_theme(self):
        """Apply dark theme to all widgets"""
        bg_color = '#2b2b2b'
        fg_color = 'white'

        # Update root and main frames
        self.root.configure(bg=bg_color)
        for widget in self.root.winfo_children():
            self.update_widget_theme(widget, bg_color, fg_color)

    def apply_light_theme(self):
        """Apply light theme to all widgets"""
        bg_color = '#f0f0f0'
        fg_color = 'black'

        # Update root and main frames
        self.root.configure(bg=bg_color)
        for widget in self.root.winfo_children():
            self.update_widget_theme(widget, bg_color, fg_color)


    def log_message(self, message):
        timestamp = datetime.now().strftime("%H:%M:%S")
        log_entry = f"[{timestamp}] {message}"
        self.log_messages.append(log_entry)

        # Update progress screen log if visible
        if self.progress_screen_frame:
            self.log_text.insert(tk.END, log_entry + "\n")
            self.log_text.see(tk.END)

    def clear_log(self):
        self.log_messages.clear()
        if self.progress_screen_frame:
            self.log_text.delete(1.0, tk.END)

    def validate_inputs(self):
        if not self.input_files:
            messagebox.showerror("Error", "Please add at least one input file")
            return False
        if not self.output_folder.get():
            messagebox.showerror("Error", "Please select an output folder")
            return False
        return True

    def start_processing(self):
        if not self.validate_inputs():
            return

        # Reset counters
        self.files_processed = 0
        self.files_with_errors = 0
        self.processing_start_time = time.time()

        self.is_processing = True
        self.start_button.config(state="disabled")
        self.stop_button.config(state="normal")

        # Clear previous log if progress screen is visible
        if self.progress_screen_frame:
            self.log_text.delete(1.0, tk.END)

        # Start processing in a separate thread
        self.processing_thread = threading.Thread(target=self.process_rasters)
        self.processing_thread.daemon = True
        self.processing_thread.start()

        # Start progress screen update timer
        self.update_progress_timer()

    def update_progress_timer(self):
        if self.is_processing:
            self.update_progress_screen()
            self.root.after(1000, self.update_progress_timer)  # Update every second

    def stop_processing(self):
        self.is_processing = False
        self.start_button.config(state="normal")
        self.stop_button.config(state="disabled")
        self.progress_label.config(text="Processing stopped")
        self.log_message("Processing stopped by user")

    def clip_raster_to_shapefile(self, raster_path, shapefile_path):
        try:
            with rasterio.open(raster_path) as src:
                shapefile = gpd.read_file(shapefile_path)
                shapefile = shapefile.to_crs(src.crs)

                out_image, out_transform = mask(src, shapefile.geometry, crop=True)
                out_meta = src.meta.copy()
                out_meta.update({
                    "height": out_image.shape[1],
                    "width": out_image.shape[2],
                    "transform": out_transform
                })

                return out_image, out_meta

        except Exception as e:
            self.files_with_errors += 1
            self.log_message(f"❌ Error clipping {os.path.basename(raster_path)}: {str(e)}")
            return None, None

    def clip_array_with_shapefile(self, array, transform, shapefile_path, nodata_val, src_crs):
        try:
            shapefile = gpd.read_file(shapefile_path)
            shapefile = shapefile.to_crs(src_crs)

            mask_geom = [mapping(geom) for geom in shapefile.geometry]

            mask_arr = geometry_mask(
                geometries=mask_geom,
                transform=transform,
                invert=True,  # ← Keep values *inside* geometry as True
                out_shape=(array.shape[1], array.shape[2])
            )

            # Apply mask using the nodata_val you defined earlier (0)
            for i in range(array.shape[0]):
                array[i][~mask_arr] = nodata_val  # Outside: set to nodata (0)

            return array, transform

        except Exception as e:
            self.log_message(f"❌ Error in clip_array_with_shapefile: {e}")
            return array, transform

    def process_rasters(self):
        try:
            input_files = self.input_files
            output_folder = self.output_folder.get()

            # Create output folder if it doesn't exist
            os.makedirs(output_folder, exist_ok=True)

            # Get all .tif files
            tif_files = self.input_files

            if not tif_files:
                self.root.after(0, lambda: messagebox.showwarning("Warning", "No .tif files found in input folder"))
                self.root.after(0, self.reset_ui)
                return

            self.total_files = len(tif_files)
            self.log_message(f"Starting batch processing of {self.total_files} files")

            # Convert resolution to degrees
            #target_resolution_deg = self.target_resolution.get() / 111320
            target_resolution_deg = float(self.target_resolution.get())

            # Get resampling method
            resampling_methods = {
                "nearest": WarpResampling.nearest,
                "bilinear": WarpResampling.bilinear,
                "cubic": WarpResampling.cubic,
                "cubic_spline": WarpResampling.cubic_spline,
                "lanczos": WarpResampling.lanczos,
                "average": WarpResampling.average
            }
            resampling_method = resampling_methods.get(self.resampling_method.get(), WarpResampling.bilinear)

            total_start = time.time()

            # Define path to shapefile (you may allow user input later)
            clip_enabled = bool(self.boundary_shapefile.get().strip())
            shapefile_path = self.boundary_shapefile.get().strip()

            for i, input_raster in enumerate(tif_files):
                if not self.is_processing:
                    break

                filename = os.path.basename(input_raster)
                output_raster = os.path.join(output_folder, filename)

                self.root.after(0, lambda f=filename: self.current_file_label.config(text=f))
                self.root.after(0, lambda p=i / self.total_files * 100: self.update_progress_bar(p))
                self.root.after(0, lambda f=filename: self.progress_label.config(text=f"Processing: {f}"))

                try:
                    self.log_message(f"📂 Opening: {filename}")
                    with rasterio.open(input_raster) as src:
                        target_crs = "EPSG:4326"

                        # Step 1: Get shapefile bounds
                        if clip_enabled:
                            self.log_message("📐 Reading and transforming shapefile...")
                            shapefile = gpd.read_file(shapefile_path)
                            shapefile = shapefile.to_crs(src.crs)
                            bounds_for_transform = shapefile.total_bounds
                        else:
                            bounds_for_transform = rasterio.transform.array_bounds(src.height, src.width, src.transform)

                        # Step 2: Compute transform and size
                        self.log_message("📏 Calculating transform and output dimensions...")
                        transform, width, height = calculate_default_transform(
                            src.crs, target_crs, src.width, src.height, *bounds_for_transform,
                            resolution=target_resolution_deg
                        )

                        # Step 3: Read raw data and handle NaNs
                        pre_array = src.read()
                        nan_count = np.isnan(pre_array).sum()
                        if nan_count > 0:
                            self.log_message(f"🔍 Replacing {nan_count} NaNs with 0")
                            pre_array = np.nan_to_num(pre_array, nan=0.0)
                        else:
                            self.log_message("✅ No NaNs found")

                        # Step 4: Interpolate before resampling
                        self.log_message("🧩 Interpolating entire array before resampling...")
                        pre_array = interpolate_all(pre_array.astype(np.float32))
                        self.log_message("✅ Interpolation complete.")

                        # Step 5: Define nodata_val AFTER interpolation
                        nodata_val = 0.0

                        # Step 6: Set metadata
                        resampled_meta = src.meta.copy()
                        resampled_meta.update({
                            'crs': target_crs,
                            'transform': transform,
                            'width': width,
                            'height': height,
                            'nodata': nodata_val
                        })

                        # Step 7: Resample
                        self.log_message("🔁 Resampling raster...")
                        resampled_array = np.empty((src.count, height, width), dtype=src.dtypes[0])
                        for b in range(1, src.count + 1):
                            reproject(
                                source=pre_array[b - 1],
                                destination=resampled_array[b - 1],
                                src_transform=src.transform,
                                src_crs=src.crs,
                                dst_transform=transform,
                                dst_crs=target_crs,
                                resampling=resampling_method
                            )
                        self.log_message("✅ Resampling complete.")

                        # Step 8: Clip (if enabled)
                        if clip_enabled:
                            self.log_message("✂️ Clipping raster to shapefile...")
                            resampled_array, transform = self.clip_array_with_shapefile(
                                resampled_array, transform, shapefile_path, nodata_val, target_crs
                            )
                            resampled_meta['transform'] = transform

                            if resampled_array is None:
                                self.log_message(f"❌ Failed to clip {filename}")
                                continue
                            self.log_message("✅ Clipping complete.")

                        # Step 9: Compress if needed
                        if self.compression_type.get() != "none":
                            resampled_meta['compress'] = self.compression_type.get()

                        # Step 10: Save to disk
                        self.log_message("💾 Writing output file...")
                        with rasterio.open(output_raster, 'w', **resampled_meta) as dst:
                            dst.write(resampled_array)

                    self.files_processed += 1
                    self.log_message(f"✅ Finished: {filename}")

                except Exception as e:
                    self.files_with_errors += 1
                    self.log_message(f"❌ Error during {filename}:\n    {str(e)}")

            if self.is_processing:
                total_elapsed = time.time() - total_start
                self.root.after(0, lambda: self.update_progress_bar(100))
                self.root.after(0, lambda: self.progress_label.config(text="Processing completed!"))
                self.log_message(
                    f"🎉 All files processed! Total time: {total_elapsed:.2f}s ({total_elapsed / 60:.2f}min)")
                self.root.after(0, lambda: messagebox.showinfo("Success",
                                                               f"Processing completed!\nTotal time: {total_elapsed / 60:.2f} minutes"))

        except Exception as e:
            self.log_message(f"❌ Critical error: {str(e)}")
            self.root.after(0, lambda e=e: messagebox.showerror("Error", f"Critical error: {str(e)}"))
        finally:
            self.root.after(0, self.reset_ui)

    def reset_ui(self):
        self.is_processing = False
        self.start_button.config(state="normal")
        self.stop_button.config(state="disabled")
        if self.files_processed != self.total_files:
            self.update_progress_bar(0)
            self.progress_label.config(text="Ready to process")

def interpolate_all(array):
    """
    Interpolates all zero-valued areas (which were NaNs originally),
    replacing them with nearest valid values.
    """
    filled_array = np.copy(array)
    for b in range(array.shape[0]):
        band = array[b]
        # Identify all 0s (assumed gaps)
        mask = (band == 0)

        if np.any(mask):
            from scipy.ndimage import distance_transform_edt
            distance, indices = distance_transform_edt(mask, return_indices=True)
            band[mask] = band[tuple(indices)][mask]
            filled_array[b] = band

    return filled_array

def main():
    root = tk.Tk()
    app = RasterResamplingGUI(root)
    root.mainloop()


if __name__ == "__main__":
    main()