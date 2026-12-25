# Panduan menjaga Claude Code tetap dalam scope

Taruh file ini di folder proyek, sejajar dengan `CLAUDE.md`. Tujuannya satu: dalam 24 jam, **hanya yang ada di daftar yang dikerjakan**.

## 1. Cara pakai

1. Di awal setiap sesi Claude Code, ketik:
   `Baca CLAUDE.md dan PANDUAN_SCOPE.md. Ulangi dengan kalimatmu sendiri: tugas kita, apa yang DILARANG, dan langkah (M0 sampai M6) mana yang sedang aktif.`
   Kalau ringkasannya salah, koreksi dulu sebelum lanjut.
2. Mulai tiap langkah dengan **plan mode** (Shift+Tab sampai muncul "plan"). Minta rencana, baca, baru setujui.
3. Satu langkah, satu commit. Jangan biarkan Claude lanjut ke langkah berikutnya tanpa kamu bilang.

## 2. Pagar scope

**DALAM scope (hanya ini):**
- Model kesetimbangan unzipping DNA: WLC untuk ssDNA, energi nearest-neighbor, partisi Boltzmann, trap sebagai pegas.
- Validasi terhadap angka benchmark di `CLAUDE.md`.
- Ekstensi: slider suhu, analisis sensitivitas, heatmap lanskap energi. Editor urutan hanya di M5.
- Halaman web statis, README, METHODS.md, naskah video demo.

**LUAR scope (tolak, dan minta Claude mencatatnya di `IDE_NANTI.md`):**
- Dinamika molekul, oxDNA, kinetika (hopping, laju tarik), simulasi RNA atau protein.
- Backend, database, login, akun, framework besar (React, Next, dsb).
- Machine learning, termasuk "prediksi pakai AI".
- NUPACK, perangkat lunak lain yang lisensinya melarang web app atau penggunaan AI.
- Mengunduh atau menyalin kode penulis makalah (Code Ocean, GitHub mereka).
- Menempel gambar dari makalah ke repo, README, atau video.
- Refactor besar, ganti struktur folder, ganti bahasa, upgrade dependensi, "merapikan" kode yang sudah lolos tes.
- Fitur baru yang tidak ada di M0 sampai M6.

## 3. Aturan "berhenti dan tanya"

Claude Code harus berhenti dan bertanya kepadamu, bukan memutuskan sendiri, bila:
- ada nilai parameter yang tidak punya sumber yang bisa dibuka,
- hasil validasi meleset dari benchmark lebih dari 15%,
- Claude ingin menambah paket baru, file di luar struktur repo, atau fitur di luar daftar,
- sebuah langkah sudah memakan lebih dari 1,5 kali waktu yang dijatahkan,
- Claude ingin mengubah tes agar lulus (tes tidak boleh dilonggarkan tanpa persetujuanmu).

## 4. Kebiasaan yang mencegah melenceng

- **Tiap perintah punya batas.** Format yang aman:
  `Kerjakan M2 saja. Sentuh hanya file: core/wlc.py dan tests/test_wlc.py. Selesai kalau tes lulus. Jangan kerjakan apa pun di luar itu.`
- **Cek diff sebelum commit:** `git diff --stat`. Kalau ada file yang tidak kamu duga, minta Claude menjelaskan atau membatalkannya.
- **Tanya diri sendiri tiap jam:** "Apakah yang dikerjakan sekarang ada di M0 sampai M6?" Kalau tidak, hentikan.
- **Ide bagus di tengah jalan** masuk `IDE_NANTI.md`. Jangan dikerjakan sebelum M6 selesai.
- **Konteks panjang bikin lupa.** Tiap pindah langkah, jalankan `/clear`, lalu perintahkan lagi membaca `CLAUDE.md`.
- **Jangan beri akses lebih dari perlu.** Tolak permintaan izin untuk menjalankan perintah yang tidak kamu pahami, dan jangan aktifkan mode "terima semua" untuk langkah berisiko (instal paket, hapus file, git push).

## 5. Perintah siap pakai

**Cek scope:**
`Berhenti sebentar. Sebutkan apa yang baru kamu kerjakan, lalu nyatakan untuk tiap bagian apakah ada di CLAUDE.md. Yang tidak ada, batalkan dan catat di IDE_NANTI.md.`

**Cek sumber parameter:**
`Buat tabel semua parameter yang dipakai kode: nilai, satuan, sumber yang bisa dibuka. Yang tanpa sumber, tandai ASUMSI.`

**Cek kejujuran sebelum submit:**
`Periksa README dan METHODS.md. Cari klaim yang tidak didukung hasil tes, angka tanpa sumber, dan bagian yang terkesan menyalin makalah. Daftarkan, jangan perbaiki sendiri.`

**Review dengan subagent terpisah:**
`Buat subagent "reviewer" yang hanya boleh membaca. Tugasnya: cari kesalahan satuan, kesalahan ensembel (gaya tetap vs posisi trap tetap), dan bug. Dia tidak boleh mengedit file.`

## 6. Kalau waktu mepet, potong dalam urutan ini

1. ΔCp (pakai ΔH dan ΔS tetap, sebut sebagai pekerjaan lanjut).
2. Port ke JavaScript (cukup Python yang menghasilkan data dan halaman statis).
3. Editor urutan bebas (ganti 2 sampai 3 urutan contoh).
4. Overlay data eksperimen (cukup benchmark angka dari teks makalah).

**Jangan dipotong:** uji satuan, tabel benchmark, bagian kredit dan keterbatasan.
