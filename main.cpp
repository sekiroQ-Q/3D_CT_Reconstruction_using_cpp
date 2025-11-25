#include <iostream>
#include <vector>
#include <string>
#include <cmath>
#include <algorithm>
#include <filesystem>
#include <tiffio.h>
#include <omp.h>
#include <cstdint>

namespace fs = std::filesystem;

// --- CONFIGURATION ---
const std::string INPUT_FOLDER = "./raw/projections";
const std::string OUTPUT_FOLDER = "./final_output";
const int RECON_SIZE = 512;
const int ITERATIONS = 50;        // True SART converges faster, 15 is plenty
const float RELAXATION = 0.5f;    // Learning rate

// --- GEOMETRY SETTINGS (Match your setup) ---
const float SOD = 160.0f;         // Source to Object (mm)
const float SDD = 200.0f;         // Source to Detector (mm)
const float PIXEL_SIZE = 0.048f;  // Detector pixel size (mm)
const float VOXEL_SIZE = 0.048f;  // Recon pixel size (mm) (usually same as detector)
const float COR_OFFSET = 0.0f;    // Shift center if needed (pixels)

// --- TIFF HELPERS ---
bool readTIFF(const std::string& filename, std::vector<float>& data, int& w, int& h) {
    TIFF* tif = TIFFOpen(filename.c_str(), "r");
    if (!tif) return false;
    uint32_t width, height;
    TIFFGetField(tif, TIFFTAG_IMAGEWIDTH, &width);
    TIFFGetField(tif, TIFFTAG_IMAGELENGTH, &height);
    w = width; h = height;
    data.resize(w * h);
    uint32_t* raster = (uint32_t*)_TIFFmalloc(w * h * sizeof(uint32_t));
    if (raster) {
        if (TIFFReadRGBAImage(tif, w, h, raster, 0)) {
            for (int i = 0; i < w * h; i++) data[i] = (float)TIFFGetG(raster[i]);
        }
        _TIFFfree(raster);
    }
    TIFFClose(tif);
    return true;
}

void writeHighContrastTIFF(const std::string& filename, const std::vector<float>& data, int size) {
    TIFF* tif = TIFFOpen(filename.c_str(), "w");
    if (!tif) return;

    // Smart Contrast: Clip top 0.5% outliers to fix "Washed Out" look
    std::vector<float> sorted;
    sorted.reserve(data.size()/10);
    for(size_t i=0; i<data.size(); i+=10) sorted.push_back(data[i]);
    std::sort(sorted.begin(), sorted.end());
    
    float min_val = sorted[0];
    float max_val = sorted[(size_t)(sorted.size() * 0.995)]; // 99.5th percentile

    float range = max_val - min_val;
    if (range < 1e-6) range = 1.0f;

    std::vector<uint8_t> buffer(size * size);
    for (int i = 0; i < size * size; i++) {
        float val = data[i];
        if (val < min_val) val = min_val;
        if (val > max_val) val = max_val;
        float norm = (val - min_val) / range;
        buffer[i] = static_cast<uint8_t>(norm * 255.0f);
    }

    TIFFSetField(tif, TIFFTAG_IMAGEWIDTH, size);
    TIFFSetField(tif, TIFFTAG_IMAGELENGTH, size);
    TIFFSetField(tif, TIFFTAG_SAMPLESPERPIXEL, 1);
    TIFFSetField(tif, TIFFTAG_BITSPERSAMPLE, 8);
    TIFFSetField(tif, TIFFTAG_PHOTOMETRIC, PHOTOMETRIC_MINISBLACK);
    for (int row = 0; row < size; row++) TIFFWriteScanline(tif, &buffer[row * size], row, 0);
    TIFFClose(tif);
}

// --- TRUE SART RECONSTRUCTION (FAN BEAM) ---
void reconstructSART(const std::vector<float>& sinogram, std::vector<float>& recon, int n_proj, int w) {
    std::cout << "Running Fan-Beam SART..." << std::endl;
    
    // Pre-calculate geometry constants in VOXEL units
    float sod_vox = SOD / VOXEL_SIZE;
    float sdd_vox = SDD / VOXEL_SIZE;
    float det_spacing = PIXEL_SIZE / VOXEL_SIZE;
    float center_vol = RECON_SIZE / 2.0f;
    float center_det = (w / 2.0f) + COR_OFFSET;

    // Main Loop
    for (int iter = 0; iter < ITERATIONS; iter++) {
        
        // Iterate over projections
        for (int p = 0; p < n_proj; p++) {
            float angle = (2.0f * M_PI * p) / n_proj;
            float cos_a = std::cos(angle);
            float sin_a = std::sin(angle);

            // Source position (Rotating around object)
            float sx = -sod_vox * cos_a; // Source X
            float sy = -sod_vox * sin_a; // Source Y

            // Detector Center position
            float d_cen_x = (sdd_vox - sod_vox) * cos_a;
            float d_cen_y = (sdd_vox - sod_vox) * sin_a;

            // Detector Plane Direction (Perpendicular to source vector)
            float u_x = -sin_a; 
            float u_y = cos_a;

            // We update the volume ray by ray (Sequential SART)
            // Parallelize over detector pixels (rays)
            #pragma omp parallel for
            for (int det_idx = 0; det_idx < w; det_idx++) {
                
                float measured = sinogram[p * w + det_idx];
                
                // Calculate Detector Pixel Position
                float offset = (det_idx - center_det) * det_spacing;
                float dx = d_cen_x + offset * u_x;
                float dy = d_cen_y + offset * u_y;

                // --- 1. Forward Project (Calculate Ray Sum) ---
                float ray_sum = 0.0f;
                float weight_sum = 0.0f;

                // Ray vector math
                float ray_vec_x = dx - sx;
                float ray_vec_y = dy - sy;
                float len = std::sqrt(ray_vec_x*ray_vec_x + ray_vec_y*ray_vec_y);
                float step_x = (ray_vec_x / len) * 0.5f; // 0.5 step size
                float step_y = (ray_vec_y / len) * 0.5f;
                int n_steps = (int)(len * 2.0f); // Ensure we cross the whole volume

                // Start trace from Source
                float cx = sx + center_vol; 
                float cy = sy + center_vol;

                // Simple Ray Marching
                for (int k = 0; k < n_steps; k++) {
                    // Check if inside volume bounds
                    int ix = (int)cx;
                    int iy = (int)cy;

                    if (ix >= 0 && ix < RECON_SIZE && iy >= 0 && iy < RECON_SIZE) {
                        ray_sum += recon[iy * RECON_SIZE + ix] * 0.5f; // Value * step_size
                        weight_sum += 0.5f;
                    }

                    cx += step_x;
                    cy += step_y;
                }

                // --- 2. Calculate Correction ---
                if (weight_sum <= 1e-6) continue; // Ray missed volume
                float diff = (measured - ray_sum) / weight_sum;
                
                // --- 3. Backproject (Apply Correction) ---
                // Reset to Source
                cx = sx + center_vol;
                cy = sy + center_vol;

                for (int k = 0; k < n_steps; k++) {
                    int ix = (int)cx;
                    int iy = (int)cy;

                    if (ix >= 0 && ix < RECON_SIZE && iy >= 0 && iy < RECON_SIZE) {
                        // Atomic update needed because multiple rays might touch same voxel
                        // (Approximation: Use atomic for thread safety or just accept slight noise)
                        float change = diff * RELAXATION;
                        
                        // We use a pointer to avoid complex atomic syntax for floats in older OpenMP
                        float* voxel = &recon[iy * RECON_SIZE + ix];
                        
                        // Manual atomic float add (generic)
                        #pragma omp atomic
                        *voxel += change;
                    }
                    cx += step_x;
                    cy += step_y;
                }
            }
        }

        // Positivity constraint (Physics: density cannot be negative)
        #pragma omp parallel for
        for (int i = 0; i < RECON_SIZE * RECON_SIZE; i++) {
            if (recon[i] < 0.0f) recon[i] = 0.0f;
        }
        
        std::cout << "  Iteration " << (iter + 1) << " complete." << std::endl;
    }
}

int main() {
    std::cout << "=== FAN-BEAM SART RECONSTRUCTION ===" << std::endl;
    
    // 1. Load Data
    std::vector<std::string> files;
    if (!fs::exists(INPUT_FOLDER)) { std::cerr << "Input folder missing!" << std::endl; return 1; }
    for (const auto& entry : fs::directory_iterator(INPUT_FOLDER)) {
        if (entry.path().extension() == ".tif") files.push_back(entry.path().string());
    }
    std::sort(files.begin(), files.end());
    
    if (files.empty()) { std::cerr << "No TIFF files found." << std::endl; return 1; }
    
    int n_proj = files.size();
    int w, h;
    std::vector<float> temp;
    readTIFF(files[0], temp, w, h);
    
    std::cout << "Loading Sinogram..." << std::endl;
    std::vector<float> sinogram(n_proj * w);
    float max_val = 0;
    
    // Find max for normalization
    for(float v : temp) if(v > max_val) max_val = v;

    #pragma omp parallel for
    for (int i = 0; i < n_proj; i++) {
        std::vector<float> img;
        int iw, ih;
        readTIFF(files[i], img, iw, ih);
        for (int col = 0; col < w; col++) {
            // taking middle row for reconstruction
            float val = img[(h/2) * w + col];
            if (max_val > 10.0f) {
                float norm = val / max_val;
                if (norm < 1e-6) norm = 1e-6;
                sinogram[i * w + col] = -std::log(norm);
            } else {
                sinogram[i * w + col] = val;
            }
        }
    }

    // 2. Reconstruct
    std::vector<float> recon(RECON_SIZE * RECON_SIZE, 0.0f);
    reconstructSART(sinogram, recon, n_proj, w);

    // 3. Save
    fs::create_directories(OUTPUT_FOLDER);
    writeHighContrastTIFF(OUTPUT_FOLDER + "/fan_beam_sart.tif", recon, RECON_SIZE);
    
    std::cout << "Saved to " << OUTPUT_FOLDER << "/fan_beam_sart.tif" << std::endl;

    return 0;

}
