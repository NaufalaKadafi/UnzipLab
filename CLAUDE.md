# Proyek hackathon: UnzipLab (simulator DNA unzipping, virtual optical tweezers)

Computational Science Challenge 2026, Global Innovation League.
Halaman acara: https://computational-science.devpost.com/
**Track: Computational Physics.**

Baca juga `PANDUAN_SCOPE.md`. Aturannya mengikat sama seperti file ini.

## Tenggat
- Submit paling lambat **Sabtu, 26 Desember 2026 pukul 15.00 WIB** (00.00 PST).
- Target internal: submit pukul 12.00 WIB.

## Tujuan satu kalimat
Mereproduksi dari nol model kesetimbangan "membuka ritsleting DNA" dengan optical tweezers
dari makalah Rissone dkk. 2025, lalu menambahkan ekstensi orisinal yang bisa dimainkan juri.

Makalah acuan: Rissone, Rico-Pasto, Smith, Ritort, "DNA calorimetric force spectroscopy at single
base pair resolution", Nature Communications 16:2688 (2025), doi:10.1038/s41467-025-57340-5.
Elastisitas polimer: Everaers, Becker, Rosa, J. Chem. Phys. 154:024903 (2021).

Ini **reproduksi plus ekstensi**. Tulis begitu di mana pun, jangan pernah menyebutnya penemuan baru.

## Model (urutan perhitungan)
1. Energi bebas hibridisasi kumulatif G0(n): jumlah energi nearest-neighbor untuk n pasangan basa
   pertama dari ujung hairpin, ditambah koreksi loop di ujung.
2. Elastisitas ssDNA: worm-like chain (WLC) tak-ekstensibel. Ekstensi ssDNA sebanding dengan
   jumlah basa terlepas.
3. Untuk tiap posisi trap lambda dan tiap n: tentukan gaya f dari keseimbangan jarak (trap sebagai
   **pegas**, handle, ssDNA dari 2n nukleotida, diameter heliks sekitar 2 nm). Energi elastis
   dari integral x df.
4. Bobot Boltzmann per n memberi rata-rata gaya f(lambda). Hasilnya kurva gaya-jarak bergigi gergaji.
5. Suhu masuk lewat dG = dH - T dS per motif. Panjang persistensi ssDNA bergantung suhu.

**Kesalahan klasik yang harus dihindari:** menghitung pada gaya tetap tidak menghasilkan gigi
gergaji. Yang dipertahankan tetap adalah **posisi trap**, bukan gaya.

## Satuan
- 1 kcal/mol = sekitar 6,95 pN.nm. kBT pada 298 K = sekitar 4,11 pN.nm.
- Satu modul `units.py` yang memuat semua konversi, dengan tes. Jangan menulis angka konversi di tempat lain.
- Kondisi makalah: 1 M NaCl. Jangan campur parameter dari kondisi garam berbeda tanpa koreksi.

## Benchmark yang harus dicocokkan (dari teks makalah)
| Besaran | Nilai di makalah |
|---|---|
| Gaya rata-rata unzipping, 7 C | sekitar 20 pN |
| Gaya rata-rata unzipping, 42 C | sekitar 14 pN |
| Kemiringan terhadap suhu | -0,165 pN per K |
| Panjang persistensi ssDNA, 280 K | 0,74 nm |
| Panjang persistensi ssDNA, 315 K | 0,88 nm |

Tabel ini dibuat otomatis oleh skrip validasi (kolom: makalah, model kami, selisih %),
dan ditampilkan di aplikasi serta README. Bila meleset lebih dari 15%, **berhenti dan lapor**.

## Parameter
- Parameter nearest-neighbor: ambil dari tabel SantaLucia 2004 di Biopython
  (`Bio.SeqUtils.MeltingTemp`, lisensi BSD-3), dan kreditkan. Jangan mengarang angka.
- Panjang persistensi dan parameter ssDNA: dari makalah di atas.
- Setiap parameter dicatat di `params.json` dengan kolom nilai, satuan, dan sumber.
  Yang tidak punya sumber yang bisa dibuka diberi label ASUMSI dan ditampilkan di aplikasi.
- **Belum terverifikasi:** urutan hairpin 3593 bp milik makalah dan tabel parameter di materi
  suplemennya. Cek di jam pertama. Bila tidak ada, pakai urutan publik lain, kreditkan, dan
  nyatakan bahwa validasi hanya di tingkat level gaya dan tren suhu, bukan pola rip satu per satu.

## Larangan lisensi
- Jangan pakai NUPACK (lisensinya melarang web app dan penggunaan untuk AI).
- Jangan menyalin kode penulis makalah. Tulis implementasi sendiri dari persamaan.
- Artikel berlisensi CC BY-NC-ND 4.0: **jangan menempel atau mengadaptasi gambarnya**.
  Kutip angkanya dan sebut nomor figurnya. Semua grafik dibuat dari hasil komputasi sendiri.
- Semua pustaka dan sumber dikreditkan di README.

## Teknis
- Inti hitung: Python 3 dengan NumPy dan SciPy. Tes dengan pytest.
- Demo: satu halaman web statis (HTML, CSS, JavaScript) dengan Plotly.js, tanpa backend dan tanpa login.
  Python menghitung grid hasil (suhu tiap 1 C dari 7 sampai 42) ke file JSON, halaman membacanya.
- Hosting: GitHub Pages.
- Teks di aplikasi, README, dan submission memakai bahasa Inggris. Penjelasan ke saya dalam bahasa Indonesia.

## Struktur repo
```
core/        units.py, wlc.py, nn_energy.py, ensemble.py, sensitivity.py
tests/       satu file tes per modul inti
data/        params.json, hasil grid (JSON)
web/         index.html, app.js
docs/        METHODS.md, VALIDASI.md
README.md  CLAUDE.md  PANDUAN_SCOPE.md  IDE_NANTI.md
```

## Langkah kerja
Kerjakan berurutan, satu langkah per perintah. Setelah tiap langkah: tes lulus, commit, lalu tunggu saya.

| Langkah | Isi | Selesai bila |
|---|---|---|
| M0 | Repo, struktur, `units.py`, `params.json`, daftar sumber | Tes konversi satuan lulus |
| M1 | WLC ssDNA | Tes limit: gaya kecil linier, gaya besar mendekati panjang kontur |
| M2 | Energi nearest-neighbor G0(n) | Cocok dengan perhitungan tangan untuk urutan pendek |
| M3 | Ensembel keseimbangan: kurva gaya-jarak bergigi | Gigi gergaji muncul, gaya rata-rata 15 sampai 20 pN pada 1 M NaCl |
| M4 | Dependensi suhu dan tabel benchmark | Tren -0,165 pN per K terpenuhi dalam toleransi |
| M5 | Web statis: slider suhu, animasi ritsleting, tabel benchmark. Editor urutan hanya bila waktu ada | Demo jalan di GitHub Pages |
| M6 | Ekstensi: tornado plot sensitivitas, heatmap lanskap energi G(n, lambda), dokumentasi, naskah video | README dan METHODS.md lengkap |

Jangan menambah fitur di luar daftar ini sebelum M6 selesai. Ide tambahan masuk `IDE_NANTI.md`.

## Ekstensi orisinal (pengisi skor Innovation)
- Slider suhu dan, bila ada waktu, tombol dCp on/off.
- Analisis sensitivitas: geser tiap parameter nearest-neighbor sebesar 0,1 kcal/mol, lihat perubahan gaya.
- Heatmap lanskap energi G(n, lambda) yang menjelaskan asal lompatan diskret.
- Perbandingan dua set parameter nearest-neighbor.
- Editor urutan (opsional, M5).

## Aturan kejujuran
- Setiap angka di aplikasi dan README punya sumber atau berlabel ASUMSI.
- Bila hasil kita berbeda dari makalah, laporkan selisihnya dan dugaan penyebabnya. Jangan disetel agar cocok.
- Model ini kesetimbangan dan mengabaikan kinetika. Nyatakan di bagian keterbatasan.
- Ungkapkan bahwa Claude Code dipakai sebagai alat bantu menulis kode.
- Semua kode ditulis selama periode hackathon.

## Isi submission
Judul, deskripsi (masalah, solusi, prinsip sains, dampak), link GitHub, demo (video 2 sampai 3 menit
dan link GitHub Pages), teknologi, tantangan dan pencapaian.

Kalimat pembuka yang jujur:
"This project is a from-scratch reproduction of the equilibrium unzipping model used in Rissone et al.,
Nature Communications 16:2688 (2025), plus original extensions: [daftar]. All code was written during
the hackathon. Parameters come from [sumber]. All figures are regenerated from our own computations.
Where our results differ from the paper, we report the discrepancy and its likely cause."

Struktur halaman: Masalah, Prinsip sains, Reproduksi vs yang baru (dua kolom), Validasi (tabel benchmark),
Dampak, Teknologi, Tantangan dan pencapaian, Keterbatasan, Kredit dan lisensi.

## Penilaian
| Kriteria | Bobot |
|---|---|
| Inovasi dan kreativitas | 25% |
| Implementasi teknis | 25% |
| Ketepatan sains dan matematika | 20% |
| Dampak nyata | 20% |
| Presentasi dan dokumentasi | 10% |

Penilaian dibantu AI, keputusan akhir oleh manusia. Karena itu dokumentasi harus memetakan proyek
secara eksplisit ke kelima kriteria ini.

## Review sebelum deploy
Pakai subagent reviewer (hanya membaca) untuk mencari kesalahan satuan, kesalahan ensembel, dan bug.
