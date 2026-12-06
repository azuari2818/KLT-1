import streamlit as st
import streamlit.components.v1 as components
import pandas as pd
import json
from datetime import datetime

# ==============================================================================
# 1. KONFIGURASI HALAMAN & GAYA UI
# ==============================================================================
st.set_page_config(
    page_title="Virtual Lab KLT 3D - Simulasi Kimia Analitik",
    page_icon="🧪",
    layout="wide",
    initial_sidebar_state="expanded"
)

st.markdown("""
<style>
    .block-container { padding-top: 1.5rem; padding-bottom: 2rem; }
    .stAlert { border-radius: 8px; }
    .metric-card {
        background-color: #1e293b;
        border: 1px solid #334155;
        border-radius: 8px;
        padding: 12px;
        color: #f8fafc;
    }
    h1, h2, h3 { color: #0f172a; }
    @media (prefers-color-scheme: dark) {
        h1, h2, h3 { color: #f1f5f9; }
    }
</style>
""", unsafe_allow_html=True)

# ==============================================================================
# 2. BASIS DATA KIMIA (SENYAWA, FASE DIAM, ELUEN, & STUDI KASUS)
# ==============================================================================
COMPOUNDS_DB = {
    "Kafein": {
        "polarity": 0.65,
        "uv254": True,
        "uv366_color": None,
        "stain_color": "#78350f", # Cokelat (H2SO4 / Iodin)
        "visible_color": None,
        "desc": "Alkaloid xantin cukup polar (gugus karbonil & N-metil)."
    },
    "Parasetamol": {
        "polarity": 0.78,
        "uv254": True,
        "uv366_color": None,
        "stain_color": "#451a03",
        "visible_color": None,
        "desc": "Memiliki gugus fenol (-OH) dan amida (-NHCO-), sangat berinteraksi dengan silanol."
    },
    "Asam Asetilsalisilat (Aspirin)": {
        "polarity": 0.52,
        "uv254": True,
        "uv366_color": "#38bdf8", # Fluoresensi biru redup
        "stain_color": "#881337",
        "visible_color": None,
        "desc": "Memiliki gugus asam karboksilat dan ester, kepolaran menengah."
    },
    "Klorofil a": {
        "polarity": 0.35,
        "uv254": True,
        "uv366_color": "#ef4444", # Fluoresensi merah menyala khas klorofil
        "stain_color": "#14532d",
        "visible_color": "#15803d",
        "desc": "Pigmen porfirin dengan rantai fitol panjang (cukup non-polar)."
    },
    "Beta-Karoten": {
        "polarity": 0.08,
        "uv254": True,
        "uv366_color": None,
        "stain_color": "#9a3412",
        "visible_color": "#f97316",
        "desc": "Hidrokarbon terkonjugasi murni, sangat non-polar."
    },
    "Xantofil (Lutein)": {
        "polarity": 0.48,
        "uv254": True,
        "uv366_color": "#fde047",
        "stain_color": "#854d0e",
        "visible_color": "#eab308",
        "desc": "Karotenoid teroksigenasi (memiliki 2 gugus hidroksil)."
    },
    "Rodamin B": {
        "polarity": 0.72,
        "uv254": True,
        "uv366_color": "#fb7185", # Fluoresensi oranye-merah terang
        "stain_color": "#be123c",
        "visible_color": "#e11d48",
        "desc": "Zat warna sintetis polar dengan gugus amino dan karboksilat."
    },
    "Sudan III": {
        "polarity": 0.18,
        "uv254": True,
        "uv366_color": None,
        "stain_color": "#991b1b",
        "visible_color": "#dc2626",
        "desc": "Zat warna diazo lipofilik (non-polar)."
    }
}

SAMPLES_DB = {
    "Obat Analgesik (Campuran)": {
        "sample_components": ["Kafein", "Parasetamol", "Asam Asetilsalisilat (Aspirin)"],
        "standard_name": "Standar Kafein",
        "standard_components": ["Kafein"],
        "stain_type": "H2SO4 Pekat + Pemanasan",
        "info": "Analisis sediaan tablet sakit kepala kombinasi."
    },
    "Ekstrak Daun Bayam (Pigmen)": {
        "sample_components": ["Beta-Karoten", "Klorofil a", "Xantofil (Lutein)"],
        "standard_name": "Standar Beta-Karoten",
        "standard_components": ["Beta-Karoten"],
        "stain_type": "Uap Iodin / H2SO4",
        "info": "Pemisahan pigmen fotosintesis dari ekstrak aseton/heksana."
    },
    "Zat Warna Tekstil & Makanan": {
        "sample_components": ["Sudan III", "Rodamin B"],
        "standard_name": "Standar Rodamin B",
        "standard_components": ["Rodamin B"],
        "stain_type": "Ninhidrin / H2SO4",
        "info": "Uji penyalahgunaan pewarna sintetis berbahaya."
    },
    "Sampel Misterius X (Studi Kasus)": {
        "sample_components": ["Parasetamol", "Asam Asetilsalisilat (Aspirin)"],
        "standard_name": "Standar Parasetamol",
        "standard_components": ["Parasetamol"],
        "stain_type": "H2SO4 Pekat + Pemanasan",
        "info": "Tantangan: Identifikasi kandungan senyawa aktif dalam sampel misterius!"
    }
}

# ==============================================================================
# 3. INISIALISASI STATE APLIKASI
# ==============================================================================
default_states = {
    "lab_step": 0,           # 0: Awal, 1: Chamber Jenuh, 2: Sampel Ditotol, 3: Elusi Berjalan/Selesai
    "elution_progress": 0.0, # 0.0 hingga 1.0
    "is_eluting": False,
    "camera_preset": "front",
    "lighting_mode": "white", # white, uv254, uv366, stain
    "show_ruler": False,
    "molecular_focus": None,  # Nama senyawa untuk tampilan zoom molekul
    "quiz_score": 0,
    "user_rf_guess": 0.50
}

for key, val in default_states.items():
    if key not in st.session_state:
        st.session_state[key] = val

# ==============================================================================
# 4. MODEL KIMIA FISIKA KLT (PERHITUNGAN Rf & RESOLUSI)
# ==============================================================================
def calculate_rf(compound_name, stationary_phase, ethyl_acetate_ratio, troubleshooting_mode):
    """
    Menghitung nilai Rf berdasarkan keseimbangan termodinamika partisi/adsorpsi:
    - Fase Normal (Silika Gel): Semakin polar pelarut (Etil Asetat tinggi), Rf naik.
      Senyawa non-polar memiliki Rf lebih tinggi daripada senyawa polar.
    - Fase Terbalik (C18): Kebalikannya. Semakin non-polar pelarut (Heksana tinggi), Rf naik.
      Senyawa polar memiliki Rf lebih tinggi daripada senyawa non-polar.
    """
    comp = COMPOUNDS_DB[compound_name]
    p_comp = comp["polarity"] # 0 (non-polar) -> 1 (sangat polar)
    p_solv = ethyl_acetate_ratio / 10.0 # 0.1 (9:1) -> 0.9 (1:9)

    if stationary_phase == "Silika Gel 60 F254 (Fase Normal - Polar)":
        # Senyawa non-polar (1 - p_comp) terdorong kuat oleh pelarut
        affinity_mobile = (1.0 - p_comp) * 0.65 + (p_solv * 0.75) - (p_comp * (1.0 - p_solv) * 0.45)
    else:
        # Fase Terbalik C18 (Non-polar)
        affinity_mobile = (p_comp * 0.65) + ((1.0 - p_solv) * 0.75) - ((1.0 - p_comp) * p_solv * 0.45)

    # Batasi nilai Rf realistis antara 0.04 hingga 0.96
    rf = max(0.04, min(0.96, affinity_mobile))

    # Simulasi efek troubleshooting
    if troubleshooting_mode == "Pelat Tercelup Melewati Batas Totolan":
        rf = 0.02 # Sampel larut ke dalam eluen di dasar bejana
    return round(rf, 3)

# ==============================================================================
# 5. SIDEBAR: KONTROL VARIABEL & ALUR PRAKTIKUM
# ==============================================================================
with st.sidebar:
    st.title("🧪 Panel Kontrol Lab KLT")
    app_mode = st.radio(
        "Mode Praktikum:",
        ["Mode Terpandu (Pemula)", "Mode Eksplorasi Bebas (Sandbox)", "Kuis & Studi Kasus"],
        index=0
    )
    st.divider()

    # --- A. PARAMETER KIMIA ---
    st.subheader("1. Variabel Eksperimen")
    stationary_phase = st.selectbox(
        "Fase Diam (Pelat KLT):",
        ["Silika Gel 60 F254 (Fase Normal - Polar)", "Silika C18 (Fase Terbalik - Non-Polar)"]
    )

    ea_ratio = st.slider(
        "Rasio Eluen (n-Heksana : Etil Asetat)",
        min_value=1, max_value=9, value=5,
        format="%d bagian Etil Asetat",
        help="1 = 9:1 (Sangat Non-Polar) | 5 = 5:5 (Menengah) | 9 = 1:9 (Sangat Polar)"
    )
    hex_ratio = 10 - ea_ratio
    st.caption(f"Komposisi Fase Gerak: **{hex_ratio} n-Heksana : {ea_ratio} Etil Asetat**")

    sample_choice = st.selectbox("Pilih Sampel Uji:", list(SAMPLES_DB.keys()))
    if app_mode == "Kuis & Studi Kasus":
        sample_choice = "Sampel Misterius X (Studi Kasus)"

    st.divider()

    # --- B. TAHAPAN PRAKTIKUM STEP-BY-STEP ---
    st.subheader("2. Tahapan Praktikum 3D")

    col_s1, col_s2 = st.columns(2)
    with col_s1:
        if st.button("1️⃣ Jenuhkan Chamber", use_container_width=True, disabled=(st.session_state.lab_step >= 1)):
            st.session_state.lab_step = 1
            st.session_state.camera_preset = "chamber"
            st.rerun()
    with col_s2:
        if st.button("2️⃣ Totol Sampel", use_container_width=True, disabled=(st.session_state.lab_step < 1 or st.session_state.lab_step >= 2)):
            st.session_state.lab_step = 2
            st.session_state.camera_preset = "front"
            st.rerun()

    if st.button("3️⃣ Masukkan Pelat & Mulai Elusi", type="primary", use_container_width=True, disabled=(st.session_state.lab_step < 2)):
        st.session_state.lab_step = 3
        st.session_state.is_eluting = True
        st.session_state.camera_preset = "chamber"
        st.rerun()

    if st.button("🔄 Reset Praktikum", use_container_width=True):
        st.session_state.lab_step = 0
        st.session_state.is_eluting = False
        st.session_state.lighting_mode = "white"
        st.session_state.show_ruler = False
        st.session_state.molecular_focus = None
        st.session_state.camera_preset = "front"
        st.rerun()

    st.divider()

    # --- C. TROUBLESHOOTING / SIMULASI KESALAHAN ---
    st.subheader("3. Simulasi Kesalahan (Troubleshooting)")
    troubleshooting = st.selectbox(
        "Kondisi Praktikum:",
        [
            "Normal (Prosedur Tepat)",
            "Bercak Berekor (Tailing - Tanpa Modifikator Asam/Basa)",
            "Overloading (Penotolan Terlalu Pekat)",
            "Garis Elusi Miring (Chamber Tidak Rata / Tutup Bocor)",
            "Pelat Tercelup Melewati Batas Totolan"
        ]
    )

# ==============================================================================
# 6. KALKULASI DATA SIMULASI UNTUK DIKIRIM KE ENGINE 3D
# ==============================================================================
sample_data = SAMPLES_DB[sample_choice]
plate_height_cm = 8.0   # Panjang pelat fisik = 10 cm, jarak elusi efektif = 8.0 cm
solvent_front_cm = 8.0  # Jarak tempuh pelarut standar d_pelarut

spots_results = []

# Hitung bercak Sampel (Jalur Kiri, x = -0.35)
for comp_name in sample_data["sample_components"]:
    rf_val = calculate_rf(comp_name, stationary_phase, ea_ratio, troubleshooting)
    dist_cm = round(rf_val * solvent_front_cm, 2)
    comp_info = COMPOUNDS_DB[comp_name]
    spots_results.append({
        "lane": "Sampel",
        "x_pos": -0.32,
        "compound": comp_name,
        "rf": rf_val,
        "dist_cm": dist_cm,
        "uv254": comp_info["uv254"],
        "uv366_color": comp_info["uv366_color"],
        "stain_color": comp_info["stain_color"],
        "visible_color": comp_info["visible_color"],
        "polarity": comp_info["polarity"]
    })

# Hitung bercak Standar (Jalur Kanan, x = +0.32)
for comp_name in sample_data["standard_components"]:
    rf_val = calculate_rf(comp_name, stationary_phase, ea_ratio, troubleshooting)
    dist_cm = round(rf_val * solvent_front_cm, 2)
    comp_info = COMPOUNDS_DB[comp_name]
    spots_results.append({
        "lane": "Standar",
        "x_pos": 0.32,
        "compound": comp_name,
        "rf": rf_val,
        "dist_cm": dist_cm,
        "uv254": comp_info["uv254"],
        "uv366_color": comp_info["uv366_color"],
        "stain_color": comp_info["stain_color"],
        "visible_color": comp_info["visible_color"],
        "polarity": comp_info["polarity"]
    })

# ==============================================================================
# 7. AREA UTAMA: HEADER & PANDUAN KONTEKSTUAL
# ==============================================================================
st.title("🔬 Simulasi Praktikum Kromatografi Lapis Tipis (KLT) 3D")

if app_mode == "Mode Terpandu (Pemula)":
    step_guides = {
        0: "👉 **Langkah 1:** Klik tombol **'1️⃣ Jenuhkan Chamber'** di panel kiri untuk mengisi chamber dengan uap eluen dan kertas saring agar atmosfer jenuh.",
        1: "👉 **Langkah 2:** Chamber telah jenuh! Sekarang klik **'2️⃣ Totol Sampel'** untuk menotolkan sampel uji (kiri) dan standar (kanan) pada garis batas bawah (1 cm dari tepi bawah).",
        2: "👉 **Langkah 3:** Sampel dan standar sudah ditotolkan. Klik **'3️⃣ Masukkan Pelat & Mulai Elusi'** untuk mengamati kapilaritas dan pemisahan komponen secara real-time.",
        3: "✅ **Elusi Selesai!** Gunakan tombol **Lampu UV (254 nm / 366 nm)** atau **Pereaksi Semprot** di bawah kanvas 3D untuk memvisualisasikan bercak, lalu aktifkan **Penggaris Virtual** untuk mengukur nilai $R_f$."
    }
    st.info(step_guides[st.session_state.lab_step])

# ==============================================================================
# 8. LAYOUT 2 KOLOM: KANVAS 3D (RASIO 1:1) & PANEL VISUALISASI / ANALISIS
# ==============================================================================
col_3d, col_tools = st.columns([1.15, 1.0], gap="large")

with col_3d:
    # Baris Tombol Preset Kamera & Pencahayaan
    c_cam1, c_cam2, c_cam3, c_cam4 = st.columns(4)
    with c_cam1:
        if st.button("📷 Tampak Depan", use_container_width=True):
            st.session_state.camera_preset = "front"
            st.session_state.molecular_focus = None
    with c_cam2:
        if st.button("🧪 Sudut Chamber", use_container_width=True):
            st.session_state.camera_preset = "chamber"
            st.session_state.molecular_focus = None
    with c_cam3:
        if st.button("🔬 Zoom Molekul", use_container_width=True, disabled=(st.session_state.lab_step < 3)):
            st.session_state.camera_preset = "molecular"
            if not st.session_state.molecular_focus:
                st.session_state.molecular_focus = sample_data["sample_components"][0]
    with c_cam4:
        ruler_toggle = st.toggle("📏 Penggaris 3D", value=st.session_state.show_ruler)
        st.session_state.show_ruler = ruler_toggle

    # Tombol Sumber Cahaya & Deteksi Bercak
    st.markdown("**Deteksi Visual & Lampu UV:**")
    l1, l2, l3, l4 = st.columns(4)
    with l1:
        if st.button("☀️ Cahaya Lab", use_container_width=True, type=("primary" if st.session_state.lighting_mode == "white" else "secondary")):
            st.session_state.lighting_mode = "white"
            st.rerun()
    with l2:
        if st.button("🟣 UV 254 nm", use_container_width=True, type=("primary" if st.session_state.lighting_mode == "uv254" else "secondary")):
            st.session_state.lighting_mode = "uv254"
            st.rerun()
    with l3:
        if st.button("🔵 UV 366 nm", use_container_width=True, type=("primary" if st.session_state.lighting_mode == "uv366" else "secondary")):
            st.session_state.lighting_mode = "uv366"
            st.rerun()
    with l4:
        if st.button("💨 Semprot Reagen", use_container_width=True, type=("primary" if st.session_state.lighting_mode == "stain" else "secondary")):
            st.session_state.lighting_mode = "stain"
            st.rerun()

    # ==========================================================================
    # EMBEDDED THREE.JS 3D ENGINE (RASIO 1:1 BERSKALA PRESISI)
    # ==========================================================================
    sim_payload = json.dumps({
        "lab_step": st.session_state.lab_step,
        "is_eluting": st.session_state.is_eluting,
        "camera_preset": st.session_state.camera_preset,
        "lighting_mode": st.session_state.lighting_mode,
        "show_ruler": st.session_state.show_ruler,
        "stationary_phase": stationary_phase,
        "troubleshooting": troubleshooting,
        "spots": spots_results,
        "molecular_focus": st.session_state.molecular_focus,
        "compounds_db": COMPOUNDS_DB
    })

    threejs_html = f"""
    <!DOCTYPE html>
    <html>
    <head>
        <meta charset="utf-8">
        <style>
            body {{ margin: 0; overflow: hidden; background-color: #0f172a; font-family: system-ui, -apple-system, sans-serif; }}
            #canvas-wrapper {{
                width: 100%;
                aspect-ratio: 1 / 1;
                max-width: 620px;
                margin: 0 auto;
                position: relative;
                border-radius: 12px;
                overflow: hidden;
                box-shadow: 0 10px 25px rgba(0,0,0,0.4);
                border: 1px solid #334155;
            }}
            #hud-overlay {{
                position: absolute;
                top: 12px;
                left: 12px;
                background: rgba(15, 23, 42, 0.82);
                backdrop-filter: blur(6px);
                color: #f8fafc;
                padding: 8px 12px;
                border-radius: 8px;
                font-size: 12px;
                border: 1px solid rgba(148, 163, 184, 0.25);
                pointer-events: none;
            }}
            #hud-bottom {{
                position: absolute;
                bottom: 12px;
                right: 12px;
                background: rgba(15, 23, 42, 0.82);
                color: #94a3b8;
                padding: 6px 10px;
                border-radius: 6px;
                font-size: 11px;
                pointer-events: none;
            }}
            .badge-uv {{ color: #c084fc; font-weight: bold; }}
        </style>
        <script src="https://cdnjs.cloudflare.com/ajax/libs/three.js/r128/three.min.js"></script>
        <script src="https://cdn.jsdelivr.net/npm/three@0.128.0/examples/js/controls/OrbitControls.js"></script>
    </head>
    <body>
    <div id="canvas-wrapper">
        <div id="hud-overlay">
            <div id="hud-title" style="font-weight:700; font-size:13px; margin-bottom:2px;">Laboratorium KLT 3D (Skala 1:1)</div>
            <div id="hud-status">Status: Menunggu Persiapan</div>
        </div>
        <div id="hud-bottom">🖱️ Drag: Putar | Scroll: Zoom | Klik Kanan: Geser</div>
    </div>

    <script>
        const DATA = {sim_payload};
        const container = document.getElementById('canvas-wrapper');
        const scene = new THREE.Scene();

        // Atur pencahayaan & warna latar berdasarkan Mode Lampu
        const isDarkUV = (DATA.lighting_mode === 'uv254' || DATA.lighting_mode === 'uv366');
        scene.background = new THREE.Color(isDarkUV ? 0x05020d : 0x1e293b);

        const camera = new THREE.PerspectiveCamera(42, 1.0, 0.1, 100);
        const renderer = new THREE.WebGLRenderer({{ antialias: true }});
        renderer.setSize(container.clientWidth, container.clientWidth);
        renderer.setPixelRatio(window.devicePixelRatio);
        renderer.shadowMap.enabled = true;
        container.appendChild(renderer.domElement);

        const controls = new THREE.OrbitControls(camera, renderer.domElement);
        controls.enableDamping = true;
        controls.dampingFactor = 0.06;

        // Pencahayaan Utama
        const ambientLight = new THREE.AmbientLight(
            DATA.lighting_mode === 'uv254' ? 0x581c87 : (DATA.lighting_mode === 'uv366' ? 0x3b0764 : 0xffffff),
            isDarkUV ? 0.65 : 0.75
        );
        scene.add(ambientLight);

        const dirLight = new THREE.DirectionalLight(
            DATA.lighting_mode === 'uv254' ? 0xa855f7 : (DATA.lighting_mode === 'uv366' ? 0x6366f1 : 0xffffff),
            isDarkUV ? 0.9 : 0.85
        );
        dirLight.position.set(4, 8, 6);
        scene.add(dirLight);

        // =========================================================================
        // 1. MEJA LAB & CHAMBER KACA (BEJANA KROMATOGRAFI)
        // =========================================================================
        const tableGeo = new THREE.BoxGeometry(12, 0.3, 12);
        const tableMat = new THREE.MeshStandardMaterial({{ color: 0x0f172a, roughness: 0.8 }});
        const table = new THREE.Mesh(tableGeo, tableMat);
        table.position.y = -2.2;
        scene.add(table);

        // Grup Chamber
        const chamberGroup = new THREE.Group();
        scene.add(chamberGroup);

        // Dinding Kaca Chamber (Transparan)
        const glassMat = new THREE.MeshPhysicalMaterial({{
            color: 0xe2e8f0,
            transparent: true,
            opacity: 0.22,
            roughness: 0.1,
            metalness: 0.05,
            side: THREE.DoubleSide
        }});
        const chamberBox = new THREE.Mesh(new THREE.BoxGeometry(2.6, 4.2, 1.8), glassMat);
        chamberBox.position.y = 0.05;
        chamberGroup.add(chamberBox);

        // Tutup Kaca Chamber
        const lidGeo = new THREE.BoxGeometry(2.75, 0.14, 1.95);
        const lidMesh = new THREE.Mesh(lidGeo, new THREE.MeshPhysicalMaterial({{
            color: 0xcbd5e1, transparent: true, opacity: 0.45, roughness: 0.15
        }}));
        // Jika lab_step >= 1 dan tidak sedang memasukkan pelat, tutup terpasang
        lidMesh.position.y = (DATA.lab_step === 1 || DATA.lab_step === 3) ? 2.22 : 2.85;
        if (DATA.troubleshooting.includes("Tutup Bocor")) {{
            lidMesh.rotation.z = 0.08;
            lidMesh.position.y = 2.32;
        }}
        chamberGroup.add(lidMesh);

        // Cairan Eluen di Dasar Chamber
        const eluentDepth = DATA.troubleshooting.includes("Tercelup") ? 0.72 : 0.32;
        const eluentGeo = new THREE.BoxGeometry(2.52, eluentDepth, 1.72);
        const eluentMat = new THREE.MeshPhysicalMaterial({{
            color: 0x38bdf8, transparent: true, opacity: 0.45, roughness: 0.1
        }});
        const eluentMesh = new THREE.Mesh(eluentGeo, eluentMat);
        eluentMesh.position.y = -2.0 + (eluentDepth / 2);
        eluentMesh.visible = (DATA.lab_step >= 1);
        chamberGroup.add(eluentMesh);

        // Kertas Saring Penjenuh di Dinding Belakang Chamber
        const filterPaper = new THREE.Mesh(
            new THREE.PlaneGeometry(2.2, 3.6),
            new THREE.MeshStandardMaterial({{ color: 0xf1f5f9, side: THREE.DoubleSide, roughness: 0.9 }})
        );
        filterPaper.position.set(0, -0.1, -0.82);
        filterPaper.visible = (DATA.lab_step >= 1);
        chamberGroup.add(filterPaper);

        // =========================================================================
        // 2. PELAT KLT 3D (SKALA FISIK: LEBAR 1.6 UNIT, TINGGI 3.2 UNIT = 10 CM)
        // =========================================================================
        const plateGroup = new THREE.Group();
        scene.add(plateGroup);

        // Posisi pelat: di luar chamber saat ditotol (step 2), di dalam chamber saat elusi (step 3)
        if (DATA.lab_step === 2) {{
            plateGroup.position.set(2.4, -0.3, 0.5);
            plateGroup.rotation.x = -0.25;
        }} else if (DATA.lab_step >= 3) {{
            plateGroup.position.set(0, -0.35, 0);
            plateGroup.rotation.z = -0.05; // Sedikit bersandar
        }} else {{
            plateGroup.position.set(2.4, -0.3, 0.5);
        }}

        // Pelat Aluminium Backing
        const backing = new THREE.Mesh(
            new THREE.BoxGeometry(1.62, 3.22, 0.03),
            new THREE.MeshStandardMaterial({{ color: 0x94a3b8, metalness: 0.7, roughness: 0.3 }})
        );
        backing.position.z = -0.025;
        plateGroup.add(backing);

        // Lapisan Adsorben Silika Gel (Putih terang di cahaya biasa, berpendar hijau di UV 254 nm)
        let silicaColor = 0xf8fafc;
        let silicaEmissive = 0x000000;
        if (DATA.lighting_mode === 'uv254') {{
            silicaColor = 0x22c55e;
            silicaEmissive = 0x16a34a; // Fluoresensi indikator F254 hijau terang
        }} else if (DATA.lighting_mode === 'uv366') {{
            silicaColor = 0x1e1b4b;
            silicaEmissive = 0x090514;
        }} else if (DATA.lighting_mode === 'stain') {{
            silicaColor = 0xfef3c7; // Sedikit kekuningan setelah pemanasan/semprot
        }}

        const silicaLayer = new THREE.Mesh(
            new THREE.BoxGeometry(1.6, 3.2, 0.035),
            new THREE.MeshStandardMaterial({{
                color: silicaColor,
                emissive: silicaEmissive,
                emissiveIntensity: DATA.lighting_mode === 'uv254' ? 0.85 : 0.2,
                roughness: 0.92
            }})
        );
        plateGroup.add(silicaLayer);

        // Garis Batas Bawah (1 cm dari bawah -> y = -1.28) & Batas Atas (9 cm -> y = +1.28)
        // Tinggi elusi efektif = 2.56 unit (= 8.0 cm)
        const BASELINE_Y = -1.28;
        const TOP_LIMIT_Y = 1.28;
        const ELUTION_SPAN = TOP_LIMIT_Y - BASELINE_Y; // 2.56 unit

        function createLine(yPos, colorHex) {{
            const mat = new THREE.LineBasicMaterial({{ color: colorHex }});
            const pts = [new THREE.Vector3(-0.76, yPos, 0.022), new THREE.Vector3(0.76, yPos, 0.022)];
            const geo = new THREE.BufferGeometry().setFromPoints(pts);
            return new THREE.Line(geo, mat);
        }}
        plateGroup.add(createLine(BASELINE_Y, 0x475569));
        plateGroup.add(createLine(TOP_LIMIT_Y, 0x475569));

        // Lapisan Basah Pelarut (Solvent Front) yang bergerak naik
        const wetLayerMat = new THREE.MeshStandardMaterial({{
            color: DATA.lighting_mode === 'uv254' ? 0x15803d : 0xdbeafe,
            transparent: true,
            opacity: 0.38,
            roughness: 0.3
        }});
        const wetLayer = new THREE.Mesh(new THREE.PlaneGeometry(1.58, 0.01), wetLayerMat);
        wetLayer.position.set(0, -1.6, 0.02);
        plateGroup.add(wetLayer);

        // =========================================================================
        // 3. PIPET KAPILER & BERCAK KOMPONEN (SPOTS)
        // =========================================================================
        const capillary = new THREE.Mesh(
            new THREE.CylinderGeometry(0.015, 0.008, 1.4, 12),
            new THREE.MeshPhysicalMaterial({{ color: 0xffffff, transparent: true, opacity: 0.7 }})
        );
        capillary.position.set(-0.32, BASELINE_Y + 0.65, 0.25);
        capillary.rotation.x = 0.35;
        capillary.visible = (DATA.lab_step === 2);
        plateGroup.add(capillary);

        const spotMeshes = [];
        if (DATA.lab_step >= 2) {{
            DATA.spots.forEach((sp) => {{
                // Tentukan warna bercak sesuai mode lampu/deteksi
                let spotHex = 0x94a3b8;
                let spotOpacity = 0.0;
                let emissiveHex = 0x000000;

                if (DATA.lighting_mode === 'white') {{
                    if (sp.visible_color) {{
                        spotHex = sp.visible_color;
                        spotOpacity = 0.92;
                    }} else {{
                        spotOpacity = 0.06; // Senyawa tak berwarna samar di cahaya tampak
                    }}
                }} else if (DATA.lighting_mode === 'uv254') {{
                    if (sp.uv254) {{
                        spotHex = 0x090d16; // Pemadaman fluoresensi (bercak gelap)
                        spotOpacity = 0.92;
                    }}
                }} else if (DATA.lighting_mode === 'uv366') {{
                    if (sp.uv366_color) {{
                        spotHex = sp.uv366_color;
                        emissiveHex = sp.uv366_color;
                        spotOpacity = 0.95;
                    }} else {{
                        spotOpacity = 0.05;
                    }}
                }} else if (DATA.lighting_mode === 'stain') {{
                    spotHex = sp.stain_color || 0x78350f;
                    spotOpacity = 0.9;
                }}

                // Geometri bercak (mempertimbangkan troubleshooting)
                let scaleX = 1.0;
                let scaleY = 1.0;
                if (DATA.troubleshooting.includes("Overloading")) {{
                    scaleX = 2.1;
                    scaleY = 1.6;
                }} else if (DATA.troubleshooting.includes("Tailing")) {{
                    scaleY = 2.6;
                }}

                const spotGeo = new THREE.CircleGeometry(0.085, 24);
                const spotMat = new THREE.MeshStandardMaterial({{
                    color: spotHex,
                    emissive: emissiveHex,
                    emissiveIntensity: DATA.lighting_mode === 'uv366' ? 0.9 : 0.0,
                    transparent: true,
                    opacity: spotOpacity
                }});
                const mesh = new THREE.Mesh(spotGeo, spotMat);
                mesh.scale.set(scaleX, scaleY, 1);
                mesh.position.set(sp.x_pos, BASELINE_Y, 0.024);
                plateGroup.add(mesh);

                spotMeshes.push({{ mesh: mesh, data: sp }});
            }});
        }}

        // =========================================================================
        // 4. PENGGARIS VIRTUAL 3D (SKALA 0.0 CM HINGGA 8.0 CM)
        // =========================================================================
        const rulerGroup = new THREE.Group();
        rulerGroup.visible = DATA.show_ruler;
        rulerGroup.position.set(-0.98, 0, 0.04);
        plateGroup.add(rulerGroup);

        const rulerBody = new THREE.Mesh(
            new THREE.BoxGeometry(0.24, 2.75, 0.015),
            new THREE.MeshStandardMaterial({{ color: 0xfacc15, transparent: true, opacity: 0.88 }})
        );
        rulerGroup.add(rulerBody);

        // Garis skala setiap 1 cm (0 s/d 8 cm)
        for (let cm = 0; cm <= 8; cm++) {{
            const yTick = BASELINE_Y + (cm / 8.0) * ELUTION_SPAN;
            const tickGeo = new THREE.BufferGeometry().setFromPoints([
                new THREE.Vector3(-0.02, yTick, 0.01),
                new THREE.Vector3(0.11, yTick, 0.01)
            ]);
            const tickLine = new THREE.Line(tickGeo, new THREE.LineBasicMaterial({{ color: 0x0f172a }}));
            rulerGroup.add(tickLine);
        }}

        // =========================================================================
        // 5. VISUALISASI TINGKAT MOLEKUL (3D MOLECULAR INTERACTION VIEW)
        // =========================================================================
        const molGroup = new THREE.Group();
        molGroup.visible = (DATA.camera_preset === 'molecular');
        molGroup.position.set(0, 3.8, 0);
        scene.add(molGroup);

        if (DATA.camera_preset === 'molecular') {{
            // Permukaan Gugus Silanol (-Si-OH) atau Rantai C18
            const isPolarSurface = DATA.stationary_phase.includes("Silika Gel");
            for (let ix = -3; ix <= 3; ix++) {{
                for (let iz = -2; iz <= 2; iz++) {{
                    // Atom Silikon
                    const si = new THREE.Mesh(
                        new THREE.SphereGeometry(0.14, 16, 16),
                        new THREE.MeshStandardMaterial({{ color: 0xf59e0b }})
                    );
                    si.position.set(ix * 0.55, -0.5, iz * 0.55);
                    molGroup.add(si);

                    // Gugus -OH (merah-putih) jika polar, atau rantai alkil (abu-abu) jika C18
                    const fg = new THREE.Mesh(
                        new THREE.CylinderGeometry(0.05, 0.05, isPolarSurface ? 0.3 : 0.65, 10),
                        new THREE.MeshStandardMaterial({{ color: isPolarSurface ? 0xef4444 : 0x64748b }})
                    );
                    fg.position.set(ix * 0.55, isPolarSurface ? -0.25 : -0.1, iz * 0.55);
                    molGroup.add(fg);
                }}
            }}

            // Molekul Analit yang sedang berinteraksi
            const focusName = DATA.molecular_focus || "Kafein";
            const compInfo = DATA.compounds_db[focusName] || {{ polarity: 0.5 }};
            const analitSphere = new THREE.Mesh(
                new THREE.SphereGeometry(0.28, 24, 24),
                new THREE.MeshStandardMaterial({{ color: 0x38bdf8, emissive: 0x0284c7, emissiveIntensity: 0.4 }})
            );
            // Semakin polar pada fase normal, semakin dekat/tertarik ke gugus silanol
            const hoverHeight = isPolarSurface ? (0.85 - compInfo.polarity * 0.65) : (0.2 + compInfo.polarity * 0.65);
            analitSphere.position.set(0, hoverHeight, 0);
            molGroup.add(analitSphere);
        }}

        // =========================================================================
        // 6. PRESET POSISI KAMERA & ANIMASI ELUSI REAL-TIME
        // =========================================================================
        if (DATA.camera_preset === 'front') {{
            camera.position.set(plateGroup.position.x, plateGroup.position.y, 4.3);
            controls.target.set(plateGroup.position.x, plateGroup.position.y, 0);
        }} else if (DATA.camera_preset === 'chamber') {{
            camera.position.set(3.2, 1.4, 4.8);
            controls.target.set(0, 0, 0);
        }} else if (DATA.camera_preset === 'molecular') {{
            camera.position.set(0, 4.8, 3.6);
            controls.target.set(0, 3.8, 0);
        }}

        let progress = (DATA.lab_step >= 3) ? 0.0 : 0.0;
        const hudStatus = document.getElementById('hud-status');

        function animate() {{
            requestAnimationFrame(animate);

            if (DATA.lab_step === 0) {{
                hudStatus.innerText = "Status: Chamber Kosong (Siap Penjenuhan)";
            }} else if (DATA.lab_step === 1) {{
                hudStatus.innerText = "Status: Chamber Jenuh Uap Eluen";
            }} else if (DATA.lab_step === 2) {{
                hudStatus.innerText = "Status: Sampel & Standar Ditotolkan (Garis 1.0 cm)";
            }} else if (DATA.lab_step >= 3) {{
                if (progress < 1.0) {{
                    progress += 0.008; // Kecepatan kapilaritas animasi
                    if (progress > 1.0) progress = 1.0;
                }}

                // Update tinggi permukaan eluen yang merambat naik
                const currentFrontY = -1.6 + progress * (TOP_LIMIT_Y - (-1.6));
                const wetHeight = currentFrontY - (-1.6);
                wetLayer.scale.y = wetHeight / 0.01;
                wetLayer.position.y = -1.6 + (wetHeight / 2);

                if (DATA.troubleshooting.includes("Miring")) {{
                    wetLayer.rotation.z = 0.09 * progress;
                }}

                // Update posisi setiap bercak sesuai Rf dan progress elusi
                spotMeshes.forEach((item) => {{
                    const targetY = BASELINE_Y + (item.data.rf * ELUTION_SPAN);
                    const currentY = BASELINE_Y + progress * (targetY - BASELINE_Y);
                    item.mesh.position.y = currentY;
                    if (DATA.troubleshooting.includes("Miring")) {{
                        item.mesh.position.y += item.data.x_pos * 0.14 * progress;
                    }}
                }});

                const pct = Math.round(progress * 100);
                hudStatus.innerText = progress < 1.0
                    ? `Proses Elusi Berjalan... (${{pct}}%)`
                    : `Elusi Selesai (Batas Pelarut = 8.0 cm) | Mode: ${{DATA.lighting_mode.toUpperCase()}}`;
            }}

            controls.update();
            renderer.render(scene, camera);
        }}
        animate();
    </script>
    </body>
    </html>
    """
    components.html(threejs_html, height=635)

# ==============================================================================
# 9. KOLOM KANAN: ANALISIS DATA, KALKULATOR Rf, MIKROSKOPIS & EKSPOR
# ==============================================================================
with col_tools:
    tab1, tab2, tab3 = st.tabs(["📊 Analisis & Kalkulator Rf", "🧬 Teori & Zoom Molekul", "📝 Kuis & Ekspor Laporan"])

    # --- TAB 1: ANALISIS BERCAK & KALKULATOR RF ---
    with tab1:
        st.subheader("Profil Pemisahan & Perhitungan $R_f$")
        st.caption(f"Sampel: **{sample_choice}** | Pembanding: **{sample_data['standard_name']}**")

        if st.session_state.lab_step < 3:
            st.warning("Jalankan proses elusi hingga tahap 3 terlebih dahulu untuk melihat data kuantitatif bercak.")
        else:
            # Kalkulator Interaktif Rf
            with st.expander("🧮 Kalkulator Latihan Nilai Rf (Hitung Mandiri)", expanded=True):
                c_rf1, c_rf2 = st.columns(2)
                with c_rf1:
                    d_spot = st.number_input("Jarak bercak d_bercak (cm):", min_value=0.0, max_value=8.0, value=4.0, step=0.1)
                with c_rf2:
                    d_solv = st.number_input("Jarak pelarut d_pelarut (cm):", min_value=1.0, max_value=8.0, value=8.0, step=0.1)
                rf_calc = d_spot / d_solv
                st.latex(rf"R_f = \frac{{{d_spot:.2f}\text{{ cm}}}}{{{d_solv:.2f}\text{{ cm}}}} = {rf_calc:.3f}")

            # Tabel Hasil Pengamatan Otomatis
            df_results = pd.DataFrame([
                {
                    "Jalur": r["lane"],
                    "Senyawa": r["compound"],
                    "d_bercak (cm)": r["dist_cm"],
                    "d_pelarut (cm)": solvent_front_cm,
                    "Nilai Rf": r["rf"],
                    "UV 254 nm": "Gelap (Quenching)" if r["uv254"] else "-",
                    "UV 366 nm": r["uv366_color"] if r["uv366_color"] else "Tidak Berfluoresensi"
                }
                for r in spots_results
            ])
            st.dataframe(df_results, use_container_width=True, hide_index=True)

            # Kesimpulan Otomatis Perbandingan Sampel vs Standar
            std_rf = [r["rf"] for r in spots_results if r["lane"] == "Standar"][0]
            std_name = sample_data["standard_components"][0]
            matched = any(abs(r["rf"] - std_rf) < 0.01 for r in spots_results if r["lane"] == "Sampel")

            if troubleshooting == "Pelat Tercelup Melewati Batas Totolan":
                st.error("⚠️ **Kesalahan Kritis:** Permukaan eluen lebih tinggi dari garis totolan (1 cm), sehingga seluruh bercak larut ke dasar chamber.")
            elif matched:
                st.success(f"✅ **Identifikasi Positif:** Bercak pada sampel memiliki nilai $R_f = {std_rf}$ yang identik dengan **{std_name}**.")

    # --- TAB 2: ZOOM-IN TINGKAT MOLEKUL & TROUBLESHOOTING ---
    with tab2:
        st.subheader("Interaksi Tingkat Molekul (Adsorpsi vs. Partisi)")
        selected_mol = st.selectbox(
            "Pilih Senyawa untuk Inspeksi Molekuler:",
            sample_data["sample_components"]
        )
        if st.button("🔍 Fokus Kamera 3D ke Permukaan Silika", use_container_width=True):
            st.session_state.molecular_focus = selected_mol
            st.session_state.camera_preset = "molecular"
            st.rerun()

        mol_detail = COMPOUNDS_DB[selected_mol]
        st.markdown(f"""
        * **Senyawa:** {selected_mol}
        * **Indeks Kepolaran Relatif:** `{mol_detail['polarity']} / 1.00`
        * **Karakteristik Kimia:** {mol_detail['desc']}
        * **Mekanisme pada {stationary_phase.split('(')[0]}:**
          {"Gugus silanol (-Si-OH) membentuk ikatan hidrogen & interaksi dipol-dipol dengan gugus polar analit. Semakin polar senyawa, semakin kuat tertahan di fase diam (Rf kecil)." if "Silika Gel" in stationary_phase else "Rantai oktadesil (C18) bersifat hidrofobik. Senyawa non-polar tertahan oleh gaya dispersi London, sementara senyawa polar cepat terbawa eluen."}
        """)

        st.divider()
        st.subheader("Panduan Diagnosis Kesalahan (Troubleshooting)")
        st.markdown("""
        * **Bercak Berekor (Tailing):** Terjadi pada senyawa asam/basa lemah yang berinteraksi terlalu kuat dengan gugus silanol bebas. *Solusi:* Tambahkan sedikit asam asetat atau trietilamina (1%) ke eluen.
        * **Overloading:** Konsentrasi sampel terlalu pekat sehingga kapasitas adsorpsi lokal jenuh dan bercak melebar.
        * **Garis Elusi Miring:** Bejana tidak datar atau penjenuhan uap pelarut tidak merata.
        """)

    # --- TAB 3: KUIS STUDI KASUS & EKSPOR LAPORAN ---
    with tab3:
        st.subheader("🎯 Tantangan Identifikasi Sampel Misterius")
        st.write("Atur rasio eluen agar komponen pada **Sampel Misterius X** terpisah dengan baik ($\Delta R_f > 0.15$), lalu jawab pertanyaan berikut:")

        guess_compound = st.multiselect(
            "Senyawa apa saja yang terkandung dalam Sampel Misterius X berdasarkan kecocokan nilai Rf & profil UV?",
            list(COMPOUNDS_DB.keys()),
            default=[]
        )
        if st.button("Periksa Jawaban Studi Kasus", type="primary"):
            target_set = set(SAMPLES_DB["Sampel Misterius X (Studi Kasus)"]["sample_components"])
            if set(guess_compound) == target_set:
                st.balloons()
                st.success("🎉 **Tepat Sekali!** Sampel Misterius X terbukti mengandung **Parasetamol** dan **Asam Asetilsalisilat (Aspirin)**.")
            else:
                st.error("❌ Belum tepat. Bandingkan nilai Rf dan pendaran UV 366 nm (Aspirin berpendar biru redup) dengan data pustaka!")

        st.divider()
        st.subheader("📥 Ekspor Laporan Praktikum")
        report_text = f"""LAPORAN PRAKTIKUM VIRTUAL KROMATOGRAFI LAPIS TIPIS (KLT)
Tanggal: {datetime.now().strftime('%d %B %Y, %H:%M WIB')}
====================================================================
1. PARAMETER EKSPERIMEN
- Fase Diam : {stationary_phase}
- Fase Gerak: n-Heksana : Etil Asetat ({hex_ratio} : {ea_ratio})
- Sampel Uji: {sample_choice}
- Pembanding: {sample_data['standard_name']}
- Kondisi   : {troubleshooting}

2. DATA PENGAMATAN & NILAI Rf (Jarak Pelarut = {solvent_front_cm} cm)
"""
        for r in spots_results:
            report_text += f"- [{r['lane']}] {r['compound']}: d_bercak = {r['dist_cm']} cm | Rf = {r['rf']}\n"

        report_text += f"""
3. KESIMPULAN
Pemisahan komponen terjadi berdasarkan perbedaan kepolaran antara fase diam dan fase gerak.
Semakin besar rasio etil asetat, kepolaran eluen meningkat sehingga nilai Rf senyawa polar turut meningkat.
"""
        st.download_button(
            label="📄 Unduh Laporan Praktikum (.txt)",
            data=report_text,
            file_name=f"Laporan_KLT_3D_{datetime.now().strftime('%Y%m%d_%H%M')}.txt",
            mime="text/plain",
            use_container_width=True
        )