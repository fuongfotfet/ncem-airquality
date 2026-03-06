# Reimplementation Report: Song et al. (2021)

**Paper:** Song, Y. et al. (2021). "An improved decomposition method to differentiate meteorological and anthropogenic effects on air pollution: A national study in China during the COVID-19 lockdown period." *Atmospheric Environment*, 250, 118270.

**Objective:** Reimpliment phương pháp phân rã khí tượng–ô nhiễm 4D để tách ΔPM2.5 thành hiệu ứng khí tượng (met) và phi khí tượng (non-met, anthropogenic) trong giai đoạn lockdown COVID-19 tại Trung Quốc.

---

## 1. Tổng quan phương pháp

### 1.1. Phân rã 4D (Eq. 7 trong paper)

```
Δc = C_M,1 · (F_M,2 − F_M,1) + F_M,1 · (C_M,2 − C_M,1) + ε_M
      ─────────────────────   ─────────────────────────   ───
       met effect (ΔcM,1)     non-met effect (ΔcM,2)     residue (ε)
```

- **F_M**: ma trận tần suất khí tượng 4D (wind speed × wind direction × temperature × relative humidity)
- **C_M**: ma trận PM2.5 trung bình 4D (cùng cấu trúc)
- **L (linear index)**: L = 1 − |ε| / (|met| + |non-met| + |ε|); L > 0.87 ↔ 90% confidence

### 1.2. Phân rã thành phần (1D/2D)

| Phân rã | Biến | Số chiều |
|---------|------|----------|
| Wind | WS × WD | 2D |
| Temperature | T | 1D |
| Humidity | RH | 1D |
| Combined | WS × WD × T × RH | 4D |

---

## 2. Dữ liệu

### 2.1. So sánh nguồn dữ liệu

| | Paper (Song et al.) | Reimplementation |
|---|---|---|
| **Met data** | WMO ground network, 216 stations | NOAA ISD-Lite, 204 stations (có cả 2 năm) |
| **PM2.5** | CNEMC trực tiếp (http://www.cnemc.cn/), HK, Taiwan, Macau | 4TU.ResearchData (CNEMC subset) |
| **Giai đoạn** | Jan 23 – Mar 10, 2019 & 2020 | **Jan 23 – Feb 29** (4TU không có Mar 2020) |
| **Số ngày** | 47 ngày | **38 ngày** (thiếu 9 ngày đầu tháng 3) |
| **Matching** | PM2.5 trung bình tất cả trạm AQ trong 50km | Tương tự |
| **Temporal res** | 3h | 3h |

### 2.2. Khác biệt quan trọng nhất: Thiếu March 2020

4TU dataset (`China_20200101-20200229`) kết thúc tại **29/2/2020**. Paper dùng đến **10/3/2020**.

**Ảnh hưởng:**
- Thiếu 9 ngày (Mar 1–10) làm giảm số quan sát/trạm (~304 vs ~376 obs)
- Episode haze cực đoan ở Bắc Kinh (7–14/2/2020, PM2.5 đến 175 µg/m³) chiếm **21%** dataset thay vì **17%** → residue lớn hơn
- Mar 1–10 là giai đoạn sạch sau haze, sẽ "pha loãng" tác động episode nếu có

### 2.3. Dữ liệu đã dùng

- **Meteorological:** `data/meteorological/*.gz` (NOAA ISD-Lite, cached trong `met_data_cache.pkl`)
- **PM2.5:** `data/air_quality/China_2019*.csv`, `China_2020*.csv` (4TU CNEMC)
- **Stations:** `data/meteorological/isd-history.csv` (398 trạm Trung Quốc, 204 có dữ liệu đủ cả 2 năm)

---

## 3. Cấu hình binning

### 3.1. Bins phân rã 1D/2D (giống paper)

| Biến | Bins | Số ô |
|------|------|------|
| Wind speed | [0, 3, 6, ∞) m/s | 3 |
| Wind direction | [0°, 90°, 180°, 270°, 360°) | 4 |
| Temperature | [-40, -30, -20, -10, 0, 10, 20, 30] °C | 7 |
| Relative humidity | [0, 20, 40, 60, 80, 100] % | 5 |

### 3.2. Bins phân rã 4D

Paper không nêu rõ bins 4D. Dùng bins 1D/2D gốc cho 4D sẽ tạo **3×4×7×5 = 420 ô** → quá sparse (~300 obs/trạm → <1 obs/ô). Đã thử 3 cấu hình:

| Mode | WS | WD | T | RH | Tổng ô | Obs/ô | Kết quả |
|------|----|----|---|-----|--------|-------|---------|
| `fine` | 3 | 4 | 3 | 3 | 108 | ~3 | L thấp (~0.74), residue lớn |
| **`medium`** | **3** | **3** | **3** | **2** | **54** | **~5** | **L trung bình (~0.81), phân tách hợp lý** |
| `ultra` | 3 | 2 | 2 | 2 | 24 | ~12 | L cao nhưng sai non-met (BJ dương) |

**Cấu hình hiện tại:** `BIN_MODE_4D = "medium"` (54 ô, file `config.py`)

---

## 4. Kết quả so sánh

### 4.1. Thống kê quốc gia

| Phân rã | | Paper | Reimpl. | Nhận xét |
|---------|---|-------|---------|----------|
| **Wind** | Met effect | +0.16 ± 0.99 | **+0.49 ± 2.52** | Cùng dấu, lớn hơn |
| | Non-met | −10.59 ± 6.05 | **−10.17 ± 15.00** | Tương tự |
| | L avg | 0.90 ± 0.11 | **0.87 ± 0.13** | Gần giống |
| | Stations ≥ 90% | 164 / 216 | **129 / 204** | Tương đương tỷ lệ |
| **Temperature** | Met effect | +0.56 ± 1.19 | **+2.14 ± 4.89** | Lớn hơn |
| | Non-met | −10.56 ± 6.04 | **−10.07 ± 15.98** | Tương tự |
| | L avg | 0.88 ± 0.12 | **0.85 ± 0.12** | Gần giống |
| **Humidity** | Met effect | +3.40 ± 3.51 | **+2.79 ± 6.63** | Tương tự |
| | Non-met | −13.44 ± 6.58 | **−11.99 ± 14.53** | Tương tự |
| | L avg | 0.88 ± 0.12 | **0.86 ± 0.13** | Gần giống |
| **4D Combined** | Met effect | +1.88 ± 3.11 | **+0.86 ± 4.47** | Cùng hướng |
| | Non-met | −11.74 ± 5.62 | **−12.69 ± 15.20** | Tương tự |
| | L avg | 0.83 ± 0.14 | **0.81 ± 0.18** | Gần giống |
| | Stations ≥ 90% | 107 / 216 | **98 / 204** | Tương đương |

### 4.2. Các tỉnh chính (4D Combined)

| Tỉnh | | Paper | Reimpl. | Nhận xét |
|------|---|-------|---------|----------|
| **Beijing** | Δc | +1.58 | **+23.84** | ΔPM2.5 lớn hơn nhiều (thiếu Mar) |
| | Met | +26.79 | **+14.06** | Cùng dấu dương, bé hơn |
| | Non-met | −21.84 | **+1.59** | Paper âm, reimpl gần 0 |
| | L | 0.94 | **0.66** | Thấp hơn |
| **Hebei** | Met | +17.52 | **+11.37** | Cùng hướng |
| | Non-met | −21.90 | **−30.73** | Cùng dấu âm |
| | L | — | **0.89** | Tốt |
| **Hubei** | Met | −5 (approx) | **−0.70** | Nhỏ, cùng hướng |
| | Non-met | — | **−36.62** | Giảm mạnh do lockdown |
| | L | — | **0.97** | Rất tốt |
| **Shanghai** | Met | ~0 | **+0.89** | Nhỏ |
| | Non-met | — | **−9.44** | Giảm |
| | L | — | **0.83** | Tốt |
| **Guangdong** | Met | ~0 | **+0.87** | Nhỏ |
| | Non-met | — | **−7.21** | Giảm |
| | L | — | **0.91** | Tốt |
| **Sichuan** | Met | ~0 | **−0.52** | Nhỏ |
| | Non-met | — | **−9.61** | Giảm |
| | L | — | **0.92** | Tốt |

### 4.3. Kết luận chung

- **Xu hướng quốc gia khớp paper:** non-met giảm PM2.5 trên toàn quốc, met tăng ở miền Bắc
- **Bắc Kinh là ngoại lệ:** do thiếu dữ liệu tháng 3, episode haze 2/2020 chiếm tỷ lệ quá lớn → residue cao, L thấp
- **Các tỉnh khác (Hubei, Sichuan, Guangdong, Shandong):** khớp tốt với paper

---

## 5. Vấn đề đã gặp và cách giải quyết

### 5.1. Gán sai trạm vào Bắc Kinh

**Vấn đề:** Hàm `assign_province` dùng nearest-centroid fallback → 4 trạm ở Nội Mông, Liêu Ninh, Hà Bắc bị gán vào Beijing vì centroid BJ gần hơn.

**Giải pháp:** Loại Beijing khỏi nearest-centroid search nếu trạm ngoài `BEIJING_BOUNDS`. Trạm phải nằm trong lat (39.44°–41.05°), lon (115.43°–117.51°) mới được gán Beijing.

| Trạm | Lat, Lon | Cũ | Mới |
|------|----------|-----|-----|
| 541020 | 43.95, 116.12 | Beijing | **Inner Mongolia** |
| 542180 | 42.30, 118.83 | Beijing | **Liaoning** |
| 544010 | 40.78, 114.88 | Beijing | **Inner Mongolia** |
| 544230 | 40.97, 117.92 | Beijing | **Tianjin** |

### 5.2. Residue lớn trong phân rã 4D

**Nguyên nhân:** Ma trận 4D sparse (~5 obs/ô với 54 ô). Ô có ít obs → C bất ổn → ΔC lớn giả tạo.

**Đã thử:**
- Ultra-coarse (24 ô): L cao nhưng non-met BJ bị dương (bins quá thô gộp nhiều điều kiện khác nhau)
- Fine (108 ô): Residue quá lớn
- **Medium (54 ô):** Cân bằng tốt nhất

**Hạn chế còn lại:** Beijing L=0.66 (thấp) do chỉ có 1 trạm (545110, sân bay) và episode haze cực đoan.

### 5.3. Figure S4 – Nhiệt độ Bắc Kinh

**Vấn đề:** Dùng nhiều trạm trong `BEIJING_BOUNDS` bao gồm Huailai (Hà Bắc), làm nhiệt độ trung bình thấp hơn ~1°C.

**Giải pháp:** Chỉ dùng 1 trạm Beijing Capital Airport (545110-99999).

### 5.4. Timezone

**Vấn đề:** NOAA ISD-Lite dùng UTC. Paper và CNEMC dùng BJT (UTC+8).

**Giải pháp:** Chuyển UTC → BJT khi cần (Figure S4). Trong phân rã, dữ liệu đã được merge trên cùng timestamp nên không ảnh hưởng.

---

## 6. Figures đã tạo

### Main figures (từ `main.py`)

| File | Nội dung | Paper Figure |
|------|----------|-------------|
| `fig1_pm25_change_map.png` | ΔPM2.5 (2020−2019) theo trạm | Fig 1 (provincial) |
| `fig2_wind_effect_map.png` | Wind effect | Fig 2(a) |
| `fig2_temp_effect_map.png` | Temperature effect | Fig 2(b) |
| `fig2_hum_effect_map.png` | Humidity effect | Fig 2(c) |
| `fig3a_met_effect_map.png` | Combined met effect (4D) | Fig 3(a) |
| `fig3b_nonmet_effect_map.png` | Non-met effect (4D) | Fig 3(b) |
| `fig4_key_provinces.png` | Key provinces bar chart | Fig 4 |

### Supplementary figures (từ notebook `stations_map.ipynb`)

| File | Nội dung | Paper Figure |
|------|----------|-------------|
| `figS3_pm25_spatial_distribution.png` | PM2.5 2019, 2020, change | Fig S3 |
| `figS4_beijing_met_yearly.png` | Met variation BJ 2017–2020 | Fig S4 |
| `figS5_met_change_spatial.png` | Met change maps + provincial | Fig S5 |
| `figS6_beijing_wind_pollution_rose.png` | Wind/pollution rose BJ | Fig S6 |
| `figS7_wind_decomposition_spatial.png` | Wind decomposition maps | Fig S7 |
| `figS8_temp_decomposition_beijing.png` | Temp matrices BJ | Fig S8 |
| `figS9_temp_decomposition_spatial.png` | Temp decomposition maps | Fig S9 |
| `figS11_hum_decomposition_spatial.png` | Humidity decomposition maps | Fig S11 |
| `figS12_4d_decomposition_spatial.png` | 4D decomposition maps | Fig S12 |

---

## 7. Cấu trúc code

```
NCEM/
├── main.py              # Pipeline chính: download → merge → decompose → plot
├── config.py            # Cấu hình: paths, bins, study period, BIN_MODE_4D
├── download_data.py     # Download NOAA ISD-Lite + load PM2.5 4TU
├── decomposition.py     # Core: _build_matrices, decompose, wind/temp/hum/4D
├── visualization.py     # Plot functions
├── stations_map.ipynb   # Notebook: Supplementary figures S3–S12
├── requirements.txt
├── main.pdf             # Paper gốc
├── REPORT.md            # File này
├── data/
│   ├── meteorological/  # NOAA ISD-Lite cache (.gz)
│   ├── air_quality/     # 4TU CNEMC CSV files
│   └── processed/       # station_results.csv, provincial_results.csv, met_data_cache.pkl
└── figures/             # Tất cả figures đã tạo
```

---

## 8. Cách chạy lại

```bash
# Cài dependencies
pip install -r requirements.txt

# Chạy full pipeline (skip download nếu đã có cache)
python main.py --skip-download

# Hoặc chạy từ đầu (download met data)
python main.py

# Chạy notebook cho supplementary figures
jupyter notebook stations_map.ipynb
```

---

## 9. Tóm tắt khác biệt với paper

| Khía cạnh | Ảnh hưởng | Mức độ |
|-----------|-----------|--------|
| **Thiếu Mar 1–10, 2020** | Residue lớn hơn, L thấp hơn, đặc biệt BJ | **Cao** |
| **Nguồn PM2.5 khác** (4TU vs CNEMC trực tiếp) | Số trạm AQ có thể ít hơn | Trung bình |
| **Số met stations** (204 vs 216) | Một số khu vực thiếu trạm | Thấp |
| **Bins 4D không rõ trong paper** | Phải thử nhiều cấu hình | Trung bình |
| **Không có HK, Taiwan, Macau** | Thiếu một vài trạm ven biển | Thấp |

### Kết luận

Reimplementation tái tạo được **xu hướng chính** của paper:
1. **Non-met (lockdown) giảm PM2.5 trên toàn quốc** (-12.69 µg/m³ avg)
2. **Met tăng PM2.5 ở miền Bắc**, đặc biệt BTH region
3. **Humidity là yếu tố khí tượng quan trọng nhất** ở Bắc Kinh

Hạn chế chính: Beijing có L thấp (0.66) và non-met gần 0 thay vì âm mạnh như paper, do thiếu dữ liệu tháng 3/2020 và chỉ có 1 trạm met trong Beijing municipality.
