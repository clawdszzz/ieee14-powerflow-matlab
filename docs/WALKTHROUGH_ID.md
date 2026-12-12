# Walkthrough Kode dan Catatan Wawancara

Dokumen ini menjelaskan alur kode file per file, lalu memberi jawaban singkat untuk pertanyaan wawancara yang mungkin muncul. Semua angka berasal dari keluaran `main.m` (lihat `results/run_log.txt` dan `results/tables/`).

---

## 1. Alur besar

```
main.m
 ├─ Tahap 1  prepare_case      → tipe bus, Sbus (pu), tebakan awal (flat start)
 ├─ Tahap 2  build_ybus        → Ybus, Yf, Yt   (dicek vs makeYbus)
 ├─ Tahap 3  newton_raphson    → Vm, Va, iterasi, riwayat mismatch
 ├─ Tahap 4  compute_flows     → P/Q slack, Q bus PV, aliran saluran, rugi
 ├─ Tahap 5  validate_matpower → bandingkan dengan runpf, fig1, fig2
 ├─ Tahap 6  pv_integration    → sapuan PLTS 0–40 MW (+ sapuan lanjutan 0–300 MW)
 └─ Tahap 7  n1_contingency    → lepas tiap cabang, cek BFS, jalankan NR
```

Semua perhitungan internal dalam per unit (baseMVA = 100) dan radian. Konversi ke MW, MVAr dan derajat hanya dilakukan saat menampilkan atau menyimpan hasil.

## 2. File per file

### `main.m`
Skrip utama. Di bagian atas ada `MATPOWER_PATH` (default `../matpower`, atau dari variabel lingkungan `MATPOWER_PATH`). Skrip menambahkan folder MATPOWER yang diperlukan ke path, lalu menjalankan tahap 1–7 berurutan dan mencetak hasil pengecekan di tiap tahap. Ada `assert` yang membuat skrip berhenti kalau Ybus tidak cocok atau NR tidak konvergen.

### `src/prepare_case.m`
- Memastikan nomor bus berurutan 1..14 (`assert`).
- Mengelompokkan bus menurut kolom `BUS_TYPE`: slack (3) adalah bus 1; PV (2) adalah bus 2, 3, 6, 8; PQ (1) adalah 9 bus sisanya.
- Membentuk `Sbus = (Pg − Pd + j(Qg − Qd)) / baseMVA`, hanya dari generator yang aktif. Total beban 259,0 MW dan 73,5 MVAr.
- Flat start: |V| = 1 pu dan sudut 0. Bus slack dan bus PV langsung memakai setpoint `VG` generator, karena besaran itu memang diketahui dan tidak diiterasi.

### `src/build_ybus.m`
- Setiap cabang dimodelkan sebagai rangkaian π: admitansi seri `ys = 1/(r + jx)` dan line charging `jb/2` di tiap ujung.
- Trafo memakai rasio tap kompleks `τ = TAP·e^{jθ}` di sisi bus asal (konvensi MATPOWER). `TAP = 0` berarti saluran biasa (τ = 1).
- Elemen per cabang: `Yff = (ys + jb/2)/|τ|²`, `Ytt = ys + jb/2`, `Yft = −ys/τ*`, `Ytf = −ys/τ`.
- Shunt bus `(GS + jBS)/baseMVA` ditambahkan ke diagonal. Di case14 ada kapasitor 19 MVAr di bus 9.
- Semua elemen dirakit sekaligus dengan `sparse(...)`, yang otomatis menjumlahkan elemen di posisi yang sama.
- Keluaran tambahan `Yf` dan `Yt` memberi arus di ujung tiap cabang, dipakai untuk menghitung aliran daya.
- Hasilnya identik dengan `makeYbus`: selisih maksimum 0. Ybus berukuran 14×14 dengan 54 elemen tak nol dari 196 (27,6%).

### `src/newton_raphson.m`
- Variabel yang dicari adalah sudut di 13 bus PV + PQ dan |V| di 9 bus PQ, total 22 variabel.
- Mismatch dihitung sebagai `ΔS = Sbus − V·conj(Ybus·V)`. ΔP diambil di bus PV + PQ, ΔQ di bus PQ.
- Jacobian dibentuk dalam fungsi lokal `polar_jacobian`. Kuncinya adalah matriks bantu `E_ij = V_i·conj(Y_ij)·conj(V_j)`:
  - `Re(E_ij) = |Vi||Vj||Yij| cos(θij − δi + δj)`
  - `Im(E_ij) = −|Vi||Vj||Yij| sin(θij − δi + δj)`

  sehingga elemen di luar diagonal tiap blok bisa ditulis langsung (J1 = Im E, J2 = Re E/|Vj|, J3 = −Re E, J4 = Im E/|Vj|). Elemen diagonal ditulis dengan Pi, Qi, Gii dan Bii, misalnya J1_ii = −Qi − |Vi|²Bii. Komentar di kode menuliskan rumus asal setiap blok.
- Pembaruan: `Δx = J \ mismatch`, lalu sudut dan |V| diperbarui.
- Iterasi berhenti jika `max|mismatch| < 1e-8`. Kalau batas iterasi tercapai, fungsi mengembalikan `converged = false` tanpa error.
- Riwayat mismatch dari flat start: 0,922 → 0,100 → 7,1e-4 → 6,0e-8 → 7,8e-15 pu (4 iterasi).

### `src/compute_flows.m`
- Injeksi terhitung `S = V·conj(Ybus·V)`. Daya generator = injeksi + beban, tetapi hanya untuk besaran yang memang dicari aliran daya: P dan Q di slack, dan Q di bus PV. Besaran lain memakai nilai terjadwal.
- Aliran daya di tiap ujung cabang: `Sf = Vf·conj(Yf·V)` dan `St = Vt·conj(Yt·V)`. Rugi per cabang = `Sf + St`.
- Hasil base case: slack 232,393 MW dan −16,549 MVAr; rugi total 13,393 MW dan 30,122 MVAr.

### `src/run_powerflow.m`
Pembungkus yang menjalankan prepare → Ybus → NR → flows untuk satu kasus. Dipakai oleh studi PLTS dan N-1 supaya setiap skenario dihitung dengan rantai yang sama persis.

### `src/is_connected.m`
BFS sederhana di atas matriks ketetanggaan sparse, dimulai dari bus 1. Tidak memakai `graph`/`conncomp`, jadi juga jalan di Octave. Kalau ada bus yang tidak terjangkau, jaringan terpisah (islanded): pulau tanpa bus slack tidak punya solusi aliran daya, jadi kasus itu dilewati.

### `src/write_csv.m`, `src/save_figure.m`, `src/plot_colors.m`
Fungsi bantu: penulis CSV berbasis `fprintf` (tanpa `table`), ekspor PNG 150 dpi selebar ±1600 px lewat `print`, dan palet warna yang sama untuk semua grafik.

### `studies/validate_matpower.m`
Menjalankan `runpf` dengan NR, tol 1e-8 dan tanpa batas Q, lalu membandingkan Vm, Va, rugi dan P/Q slack. Hasil: |ΔVm| maks 5,5e-12 pu, |ΔVa| maks 2,6e-10°, selisih rugi 4,7e-10 MW. Menulis `validation.csv`, `validation_bus.csv`, fig1 dan fig2.

### `studies/pv_integration.m`
- Memilih bus PQ dengan Vm terendah, yaitu bus 4 (1,0177 pu, beban 47,8 MW).
- PLTS dimodelkan sebagai injeksi P dengan faktor daya 1, setara dengan mengurangi beban P di bus itu.
- Sapuan 0:5:40 MW: rugi turun dari 13,393 MW ke 9,461 MW (−29%), dan V bus 4 naik dari 1,0177 ke 1,0241 pu. Semua kasus konvergen dalam 4 iterasi.
- Sapuan lanjutan 0:5:300 MW (tambahan di luar rencana awal) dipakai untuk melihat titik balik: rugi minimum 3,477 MW di 185 MW PLTS. Di 300 MW rugi naik lagi ke 6,973 MW.

### `studies/n1_contingency.m`
- Tiap cabang aktif dilepas satu per satu, dicek dengan BFS, lalu NR dijalankan dari flat start.
- 20 kasus: 19 terselesaikan (4–5 iterasi), 1 islanded (saluran 7–8 adalah satu-satunya penghubung bus 8).
- Tidak ada kasus dengan bus di bawah 0,95 pu. Kasus terburuk adalah lepasnya saluran 1–2: Vm minimum 0,9935 pu di bus 5.
- Perubahan aliran dilaporkan dalam persen terhadap base case, karena case14 tidak punya rating termal. Cabang dengan aliran base < 1 MW dikecualikan supaya persentasenya tidak meledak.

---

## 3. Pertanyaan wawancara

### a. Apa beda bus slack, PV dan PQ? Besaran apa yang diketahui di masing-masing?

| Tipe | Diketahui | Dicari | Di case14 |
| --- | --- | --- | --- |
| Slack (swing, referensi) | \|V\| dan sudut δ | P dan Q | bus 1: 1,06 pu, 0°; hasil P = 232,39 MW, Q = −16,55 MVAr |
| PV (generator) | P dan \|V\| | Q dan δ | bus 2, 3, 6, 8; contoh bus 2: P = 40 MW, \|V\| = 1,045 pu; hasil Q = 43,56 MVAr |
| PQ (beban) | P dan Q | \|V\| dan δ | 9 bus; contoh bus 14: beban 14,9 MW + 5,0 MVAr; hasil \|V\| = 1,0355 pu |

Bus slack diperlukan karena rugi jaringan belum diketahui sebelum aliran daya dihitung. Ada satu generator yang harus menutup selisih antara pembangkitan dan beban + rugi (di sini 272,39 − 259,0 = 13,39 MW). Bus slack juga menjadi acuan sudut 0°.

### b. Kenapa Newton–Raphson, bukan Gauss–Seidel?
- **Konvergensi kuadratik.** Dekat solusi, jumlah digit benar kira-kira berlipat dua tiap iterasi. Di proyek ini mismatch turun 0,92 → 0,10 → 7,1e-4 → 6,0e-8 → 7,8e-15 pu, jadi hanya 4 iterasi sampai 1e-8.
- Gauss–Seidel hanya konvergen linear. Jumlah iterasinya biasanya jauh lebih banyak dan cenderung bertambah dengan ukuran sistem, dan ia lebih sensitif pada sistem yang sakit-kondisi (misalnya R/X tinggi atau saluran yang sangat pendek). Jumlah iterasi Gauss–Seidel untuk case14 **tidak dihitung** di proyek ini (TBD).
- Biaya per iterasi NR lebih besar karena harus membentuk dan menyelesaikan Jacobian. Karena Jacobian sparse, biaya itu tetap kecil, sehingga NR menjadi standar di perangkat lunak industri.

### c. Struktur Jacobian dan kenapa sparse?
- Ada empat blok: J1 = ∂P/∂δ, J2 = ∂P/∂|V|, J3 = ∂Q/∂δ, J4 = ∂Q/∂|V|. Baris untuk ΔP berasal dari bus PV + PQ (13), baris untuk ΔQ dari bus PQ (9), sehingga ukuran Jacobian 22×22.
- Sparse karena Pi dan Qi hanya bergantung pada tegangan bus i dan bus yang terhubung langsung dengannya. Kalau Yij = 0 (tidak ada saluran), turunan ∂Pi/∂δj dan seterusnya juga 0. Jadi pola Jacobian mengikuti pola Ybus: Ybus case14 hanya 54/196 elemen tak nol (27,6%), dan Jacobian 146/484 (30,2%). Di jaringan ribuan bus, persentase elemen tak nol jauh lebih kecil lagi, sehingga solver sparse sangat menghemat waktu dan memori.
- J1 dan J4 dominan (P terutama dipengaruhi sudut, Q terutama dipengaruhi |V|). Itulah dasar metode fast-decoupled.

### d. Kenapa rugi jaringan turun lalu naik saat daya PLTS terus ditambah?
- Rugi saluran sebanding dengan I²R. Tanpa PLTS, hampir semua daya aktif datang dari bus slack (bus 1) lewat saluran 1–2 (156,9 MW, rugi 4,30 MW) dan 1–5 (75,5 MW, rugi 2,76 MW). Keduanya saluran dengan rugi terbesar.
- PLTS di bus 4 memasok beban di dekatnya. Daya yang harus dikirim dari bus 1 berkurang, arus di saluran berat ikut turun, dan rugi turun cepat (kuadratik terhadap arus). Pada 0–40 MW rugi turun dari 13,393 ke 9,461 MW.
- Karena bus 4 dekat pusat beban (bus 2, 3, 4 bersama memikul 163,7 MW), titik balik tidak terjadi saat PLTS menyamai beban lokal (47,8 MW). Titik balik baru terjadi saat PLTS hampir menggantikan pembangkit slack: rugi minimum 3,477 MW di 185 MW PLTS, ketika slack tinggal 37,5 MW.
- Di atas titik itu, kelebihan daya mengalir balik ke arah bus 1 dan arus saluran membesar lagi, sehingga rugi naik. Di 300 MW slack justru menyerap 74,0 MW dan rugi kembali ke 6,973 MW.
- Intinya: rugi minimum tercapai ketika pembangkitan sedekat mungkin dengan beban sehingga aliran bersih di saluran paling kecil. Lokasi PLTS menentukan di mana titik itu berada.

### e. Bagaimana studi aliran daya dipakai saat menyambungkan PLTS atau pembangkit baru ke jaringan PLN?
- **Studi interkoneksi/penyambungan.** Sebelum pembangkit baru boleh tersambung, pengembang dan PLN memeriksa dampaknya terhadap jaringan sesuai Aturan Jaringan (Grid Code) yang berlaku. Studi aliran daya adalah langkah pertamanya.
- **Yang diperiksa dengan aliran daya:**
  1. Tegangan bus di titik sambung dan sekitarnya tetap dalam batas yang diizinkan, baik saat PLTS berproduksi maksimum (risiko tegangan lebih, seperti kenaikan V bus 4 di proyek ini) maupun nol (malam hari).
  2. Pembebanan saluran dan trafo tidak melebihi rating termal.
  3. Perubahan rugi jaringan.
  4. Kebutuhan daya reaktif, misalnya apakah inverter harus beroperasi pada faktor daya tertentu.
- **Kontingensi N-1.** Diperiksa apakah jaringan tetap aman kalau satu saluran atau trafo trip, seperti studi N-1 di proyek ini (di case14 tidak ada pelanggaran 0,95 pu; kasus terburuk saluran 1–2).
- **Penentuan kapasitas dan lokasi titik sambung.** Sapuan daya seperti studi PLTS di sini menunjukkan berapa MW yang bisa diterima sebuah gardu induk sebelum batas tegangan atau termal terlampaui (hosting capacity).
- Studi lanjutan di luar lingkup proyek ini: hubung singkat (rating pemutus), stabilitas transien dan frekuensi, serta kualitas daya (harmonisa dan flicker dari inverter).
