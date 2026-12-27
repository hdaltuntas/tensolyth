# TensoLyth — Geliştirici & AI Ajan Kılavuzu ve Yapılacaklar Listesi

Bu belge, **Rocscience RS2** (Modeler + Compute + Interpret) eşdeğeri saf Rust 2B Geoteknik Sonlu Elemanlar Analizi (FEA) platformu **TensoLyth** üzerinde çalışan geliştiriciler ve kodlama ajanları için mimari kuralları, tamamlanan temeli ve önceliklendirilmiş görev listesini (`P1` -> `P2` -> `P3`) tanımlar.

---

## 0. Mevcut Durum (27 Aralık 2026)

- **Tamamlanan:** P0, P1, P2 ve P3'ün tamamı (P3.1–P3.5). Bu listede açık iş kalmadı.
- **Doğrulama:** `cargo check` ve `cargo clippy` uyarısız, 341 testin tamamı geçiyor. `tensolyth-cli benchmark` 12 modeli referans değerlerle karşılaştırıyor; hepsi tolerans içinde. CI (`.github/workflows/ci.yml`) biçim, clippy, test ve benchmark adımlarını Windows, Ubuntu ve macOS üzerinde çalıştırıyor; hepsinde geçiyor. Rust sürümü `rust-toolchain.toml` ile sabit; yükseltince clippy'yi yeniden çalıştırın, yeni sürümler yeni uyarılar getirir.
- **Eski proje:** Python sürümü (`slipsurface.fe2d`) kaldırıldı, yerini bu Rust çalışma alanı aldı.

### Bilinen sınırlar
- `Delete` çizgilerden tek köşe silebilir, bölgelerden silemez: kenar adları sıra numarasına bağlı olduğundan mesnet ve yükler başka kenara kayardı. Bölge seçiliyken `Delete` bölgeyi siler.
- DXF nesne adlarını taşımaz (bulon grupları ve arayüz halkaları hariç) ve blokları (`INSERT`) okumaz. Koordinatlar metre sayılır; dosyanın birimi farklıysa günlükte uyarı çıkar.
- Enjeksiyonlu bulon veya ankraj kökü bir eklemi ya da arayüzlü duvarı kesiyorsa ağ üretimi nedenini söyleyip duruyor.
- Dolu çukurdaki suyun açıkta kalan duvar yüzüne basıncı yalnızca piyezometrik çizgide uygulanıyor, sızma analizinde uygulanmıyor. Su tablasının altındaki kazılar varsayılan olarak su dolu sayılır; pompayla kurutulan kazıda aşamanın `dry_excavations` seçeneğini açın ve su tablasını çukur tabanının altına indirin, yoksa taban kabarır.
- SRF arama bölgesi dikdörtgendir ve elemanları merkezlerine göre ayırır. Ayarları projeye SRF sonucuyla birlikte kaydedilir; sonuç yoksa kaydedilmez.
- Dayanım faktörü, toplam gerilme ve birim deformasyon konturları eski projelerin sonuçlarında yoktur; yeniden çözmek gerekir (arayüz bunu söyler).
- Bulon aderansı ve arayüzün plastik kayması eski projelerin sonuçlarında yoktur; yeniden çözmek gerekir.
- Kapasite zarfları kesitin göçmeye kadar elastik kaldığını varsayar; betonarmede donatının akmasından sonraki kapasiteyi göstermez. Kaplama Tasarımcısı dışındaki kaplamaların kesit ve dayanımları kapasite penceresinde girilir.
- Debi kesiti, palplanş ucu gibi tekil noktalarda biterse debiyi eksik verir (denenen ağda %13). Kesiti duvardan uzakta, zeminin dışına taşırarak çizin.
- Yeni `.tlproj` dosyalarının (sürüm 2) sonuçlarını eski TensoLyth sürümleri okuyamaz; eski dosyalar yeni sürümde açılır.
- SVG ve DXF şekilleri deforme olmamış geometriyi gösterir; deforme görünüm yalnızca PNG'de vardır.
- Akış okları ve debi yalnızca sızma koşullarıyla çözülen aşamalarda vardır.
- Süreli aşamalarda yükler süre boyunca eşit artar; ani yük için önüne süresiz bir aşama koyun. Arayüzlerin kendi aşırı boşluk suyu basıncı yoktur, normal gerilmelerinin içindedir.
- Zamana bağlı sızmada su yükleri deformasyondan etkilenmez; deformasyon da aşama sonundaki su yüklerini görür. Drenajlı malzemelerle kullanın: drenajsız malzemede aşırı basınç gecikmeyi zaten içerdiğinden gecikme iki kez sayılır; orada kararlı sızma seçin.
- Sürüklenip eğimli hale gelen yan kenar `left`/`right` kümesinden çıkar ve mesnetsiz kalır; mesnedi tuvalden yeniden atayın. `bottom` ve `top` eğimli de olabilir.
- Kademeli ağ sıklaştırma 12 geçişten sonra durur; çok dik geçişlerde ağ istenenden biraz kaba kalabilir.
- `T3` ağları drenajsız aşamalarda `mixed_undrained` açılmadan olması gerekenin çok altında oturma verir. Ayar kapalı gelir.
- Dayanım kaybında (`residual`) iç uzunluk ölçeği yoktur: göçme bandı bir eleman genişliğindedir, sonuç ağ boyutuna bağlıdır. Ağı değiştirip karşılaştırın.
- Soft Soil sünmesi yalnızca süreli aşamalarda ilerler. `mu*` açıkken ilk yükleme de zaman ister; süresiz aşamada oturma eksik kalır.
- `Hardening Soil` ve `Soft Soil` drenajlı veya drenajsız A ile çalışır. Bu iki modelde ve `MCC`'de yerçekimi yüklemesinde `OCR` etkisizdir; aşırı konsolide zeminde K0 alanı kullanın. `Hardening Soil` ve `Soft Soil` ile SRF belirgin biçimde yavaştır.
- Yayılı eklem takımları (`joint_sets`) gerilmeye bağlı rijitlikli modellerle (`MCC`, `Hardening Soil`, `Soft Soil`) kullanılamaz.
- Eklem ağlarının çevresinde ağ kendiliğinden sıklaşmaz. Aralığı eleman boyutundan küçük ağlar çözümü çok yavaşlatır.
- DXF'e yazılan eklem ağı çizgi listesi olarak döner; aralık, açı gibi üretim ayarları taşınmaz.
- Dinamik aşamalar yalnızca düzlem birim deformasyonda çalışır ve SRF'de kullanılamaz. Yükler süre boyunca eşit artar. Serbest alan kenarları düşey olmalıdır. İzleme noktası en yakın düğümün hareketini verir.
- Sürtünmeli bulonların aderans sınırı bir yük adımı geriden gelir: zemin basıncı önceki adımdan alınır.
- Ağı kesen bulonlar (`Crosses the mesh`) ağda çizgi oluşturmaz; eklemlerin içinden geçebilir. Çizgisinden kaydırılmış kaplama katmanları ince ağ ister.
- Yaylar yalnızca en az 5 köşeli ve köşe başına 35 dereceden az dönen çizgilerde tanınır. Başka bir çizginin kirişte bittiği noktanın yanındaki kenarlar düz kalır.
- Ağ yumuşatma açı korumalı Laplacian'dır; Winslow yöntemi ve ilerleyen cephe (paving) kullanılmıyor, dörtgenler üçgen eşleştirmeyle üretilir.
- Dört benchmark'ın (`plaxis_01a_footing`, `rs2_intro_tunnel_trench`, `rs2_b5_embedded_tieback`, `lined_tunnel`) referansı PLAXIS veya RS2 değil, aynı modelin dört kat ince ağlı çözümüdür. Ağ hatasını ve regresyonu yakalar, model hatasını yakalamaz.
- Eksenel simetride kaplama, kesitinin tam çevresel rijitliğiyle çalışır. Çevresel kuvvet aktarmayan duvarlarda (aralıklı kazık, kilidi gevşek palplanş) bu rijitlik fazladır. Akabilen kaplamalar (`yields_at`) yalnızca düzlem birim deformasyonda kullanılabilir.
- SRF, Hoek-Brown kayanın çekme dayanımını (`s sigci / mb`) azaltmaz: kayma dayanımını her çevre basıncında tam `1/F` azaltan ölçekleme bunu değiştirmez. Çekmeyle göçen kayada güvenlik sayısı iyimser çıkar.
- Göçmeye çok yakın duvarlarda yaklaşık elli ağdan biri çözülmüyor (denenen 48 ağda 1); hangisi olduğu yuvarlama farkına bağlı. Eleman boyutunu biraz değiştirmek yeterlidir.
- Göçmeye yakın modeller yavaş çözülüyor: c = 60 kPa kayada üç parçalı tünel yaklaşık 2 dakika sürdü.
- Çekme sınırı verilmemiş (`sig_t` yok, Rankine tepesi kapalı) ve `psi = 0` olan Mohr-Coulomb zemininde çekme gerilmesi dönüşü başarısız olabilir. Arayüz `Rankine tension cutoff` seçeneğini açık getirir.

### Açılmayan eski proje dosyaları
Kazılı aşama sonuçları veya SRF sonucu içeren `.tlproj` dosyaları kaydediliyor ama açılmıyordu (`invalid type: null`). Dosyalar sağlamdı; artık açılıyorlar. Eski SRF sonuçlarında kritik durum bulunmaz, görmek için SRF yeniden çalıştırılmalı.

### Sonuçları değiştiren düzeltmeler
Bu özellikleri kullanan eski projeler yeniden ağlanıp çözülmeli:
- İki taraflı arayüzlü duvarlar ve `Reset disp` kullanan aşamalar.
- Kürlenen püskürtme beton ve kohezyonlu `Goodman` arayüzleri.
- Duvarsız arayüz içeren sızma modelleri ve birden fazla poligondan oluşan CAD modelleri.
- Eksenel simetrik modellerdeki kaplamalar (çevresel kuvvet hesaba girmiyordu) ve temas bileşkeleri.
- Su altında `UndrainedC` zeminle veya üstünde su duran zeminle başlayan `K0Field` modelleri.
- Dilatasyonlu ya da açılıp kapanan arayüzler ve eklemler; sökülüp aynı adla geri gelen destekler.
- Yumuşayan (`h < 0`) Von Mises ve Drucker-Prager; `f_first` değeri 1 olmayan veya boşluk suyu kuralı kullanan `phi_b` emmeli SRF çözümleri.
- İki taraflı arayüzlü ve ucu model tabanına oturan duvarlar: ağ yeniden üretilince duvar ucu da mesnetlenir.
- NATM tünel kaplamaları: bazı parça sayılarında taç veya taban kenarı kaplamasız kalıyordu. Tüneli yeniden çizin.
- Arayüzlü duvara dayanan veya onu kesen kaplama, kazık ve geogridler: önce duvar çizildiyse destek duvara değil zemine bağlanıyordu.
- Köşesi sürüklenmiş çok parçalı kenarlardan seçilen mesnet ve yükler: parça kenar boyunca kayıyordu. Kaymış seçimler kendiliğinden düzelmez, yeniden seçin.
- Bulon başı veya uç ankrajı zeminin dışında olan çizimler: en yakın düğüme bağlanıyordu, artık ağ üretimi durur.
- Pekleşen (`h > 0`) Drucker-Prager'da koni tepesindeki noktalar ile pekleşen veya yumuşayan Von Mises ve Drucker-Prager'da SRF: `h` de `F` ile bölünür.
- Kürlenen kaplamada elle girilen çekme dayanımı (`Given`): kürlenmenin karesiyle değil kendisiyle orantılıdır.
- `kh` veya `kv` olan aşamadan sonra çekirdek desteği (`core_support`) kullanan aşamalar.
- Çizim değiştirilip yeniden ağlanmadan kaydedilmiş eski `.tlproj` dosyaları: ağın eski olduğu dosyada yazmıyordu, açınca ağ günceldi sanılıyordu. Yeni dosyalar bunu saklıyor.

---

## 1. Mimari Yapı (`L0`–`L6` Katmanlı DAG)

Çalışma alanı birbirine çevrimsiz yönlü çizge (DAG) olarak bağlı **10 Rust crate**'inden oluşur. **Alt katmanlar hiçbir zaman üst katmanlara (`gui`, `cli`, `io`, `cad`) bağımlı olamaz.** Kural `[dependencies]` içindir; testler `[dev-dependencies]` ile üst katmanları (örn. `tensolyth-examples`) kullanabilir.

| Katman | Crate | Sorumluluk Alanı |
|---|---|---|
| **L0** | `crates/tensolyth-core` | Birimler (`GAMMA_W`), temel enum'lar (`Analysis`, `Drainage`, `ElemType`, `PlasticFlag`), `TensoLythError` |
| **L1** | `crates/tensolyth-model` | `Mesh`, `ElementBlock`, `MaterialSpec`, `LinerSpec`, `BoltSpec`, `BondSlipSpec`, `InterfaceSpec`, `Stage`, `WaterCondition`, `InitialStress`, yaylar ve yük profilleri (`boundary.rs`), dinamik (`motion.rs`), şekil fonksiyonları (`shapes.rs`), `Model::validate()` |
| **L2** | `crates/tensolyth-mesh` | Yapısal ve yapısal olmayan (`spade` CDT) ağ üretimi, kesişim bölme, `DistanceSize`, `add_beams`, `add_bar`, `add_embedded_bonded_bar`, `add_unbonded_tendon`, `insert_interface`, `mesh_quality`, düzlemsel çizge ve yüz çıkarımı (`planar.rs`), kaya eklemleri (`joints.rs`), dörtgen ağırlıklı ağ (`quads.rs`), gerçek yaylar (`arcs.rs`), radyal halkalar (`radial.rs`), ağ yumuşatma (`smoothing.rs`), ağı kesen bulonlar (`crossing.rs`) |
| **L3** | `crates/tensolyth-fem` | Eleman kinematiği (`T3`, `T6`, B-bar `Q4`, `Q8`), elasto-plastik bünye modelleri (ortak yüzey dönüşü `surfaces.rs`), `faer` + Ruiz ölçeklemeli paralel seyrek LU (`linsolve.rs`), `rayon` paralel Gauss integrasyonu, aşamalı sızma (`seepage.rs`), statik/SRF çözücü, dinamik (`dynamic.rs`), yaylar (`springs.rs`), eğik mesnet ve ağı kesen bulon bağları (`ties.rs`), malzeme bazlı su basıncı (`pore_rules.rs`) |
| **L4** | `crates/tensolyth-post` | Zienkiewicz-Zhu `spr_stress`, asal gerilmeler, `line_profile`, `gravity_equilibrium_budget`, `compute_contact_resultants`, `beam_force_profile` |
| **L5a** | `crates/tensolyth-cad` | Parametrik 2B CAD (`Drawing`), NATM tünel kesiti ve aşamaları (`tunnel.rs`, `natm.rs`), kompozit kaplama (`LiningSystem`, `lib.rs`), bulon/ankraj (`bolts.rs`), ağ ayarları (`meshing.rs`), eklem ağları (`network.rs`), yüz tabanlı bölge numaralama (`regions.rs`), yeniden ağlama aktarımı (`transfer_model`), nesne yakalama (`snap.rs`), seçme/sürükleme/silme (`edit.rs`), katmanlı DXF içe/dışa aktarım (`dxf_exchange.rs`) |
| **L5b** | `crates/tensolyth-io` | `.tlproj` ZIP paketi (`ProjectBundle`: `manifest.json`, `drawing.json`, `model.json`, `results.json`, `srf.json`), VTU, CSV ve HTML rapor çıktıları |
| **L6** | `crates/tensolyth-examples` | Analitik ve geoteknik doğrulama modelleri (Prandtl, Kirsch, Dupuit, Bishop şevi, RS2 B5 ankrajlı palplanş, NATM tünel) |
| **L6** | `crates/tensolyth-cli` | Başsız (headless) toplu çözüm, SRF ve benchmark komut satırı aracı (`tensolyth-cli`) |
| **L6** | `crates/tensolyth-gui` | `eframe`/`egui` masaüstü CAD Modeler + FEA + Interpret arayüzü (`tensolyth`) |

Detaylı teknik belgeler `docs/` dizinindedir (`docs/README.md`, `docs/architecture.md`, `docs/fem-and-geomechanics.md`, `docs/cad-and-meshing.md`, `docs/file-formats-and-cli.md`, `docs/desktop-workbench.md`, `docs/verification-and-roadmap.md`).

---

## 2. Derleme, Test ve Doğrulama Komutları

Her özellik veya hata düzeltmesinden sonra aşağıdaki kontroller **sıfır uyarı ve %100 başarı** ile geçmelidir:

```powershell
# 1. Tüm hedeflerde hızlı tip ve uyarı kontrolü
cargo check --workspace --all-targets

# 2. Doğrulama ve regresyon test paketi (release modunda derleme hariç makineye göre 5-12 dk sürer)
cargo test --workspace --release
# CI aynı testleri Ubuntu'da taşma ve debug_assert denetimleriyle de çalıştırır:
# cargo test --workspace --profile checked

# 3. Geoteknik benchmark doğrulaması (12 model, referans değerlerle; ~20 sn)
cargo run --release --bin tensolyth-cli -- benchmark

# 4. Biçim ve clippy (CI bunları hata sayar; clippy izinleri kök Cargo.toml'da)
cargo fmt --all -- --check
cargo clippy --workspace --all-targets -- -D warnings

# Masaüstü arayüzü
cargo run --release --bin tensolyth
```

> **Windows / PowerShell Notu:** Geliştirme ortamında PowerShell 5.1 kullanıldığında komutları `&&` yerine `;` ile zincirleyin ve `$LASTEXITCODE` kontrolü yapın.

---

## 3. Fiziksel Kurallar ve Değişmez Mühendislik İlkeleri (Guardrails)

1. **Birim Sistemi:** Tüm çözücü ve veri modeli tutarlı olarak **`kN, m, kPa, s, derece`** kullanır (`GAMMA_W = 9.81 kN/m^3`).
2. **Gerilme ve Boşluk Suyu İşaret Kabulü:**
   - Sürekli ortam gerilme ve birim deformasyon tensörleri `[sxx, syy, szz, txy]` **çekme pozitiftir** (basınç negatif).
   - Boşluk suyu basıncı `p` ve aşırı boşluk suyu basıncı `pe` **basınç pozitiftir** (`p > 0` su tablası altında sıkışma).
   - Efektif gerilme bağıntısı: $\boldsymbol{\sigma}_{\text{tot}} = \boldsymbol{\sigma}' - \mathbf{m} p$ (`m = [1, 1, 1, 0]`). `Drainage::UndrainedC` toplam gerilme modelidir (`phi == 0`); bu bölgelerde Biot efektif boşluk suyu kuvveti uygulanmaz, saklanan gerilme ve K0 toplam gerilmeye aittir. Efektif gerilme gereken yerde `effective_stress` kullanılır.
3. **Sınır Yükleri ve Arayüzler (`IFACE4` / `IFACE6`):**
   - `EdgeLoad.qn > 0` yüzeye dik olarak **malzeme içine doğru** basar.
   - Sıfır kalınlıklı arayüzlerde `n_unit` her zaman `face1`'den `face2`'ye doğru yönlenir (`InterfaceSide::Right` üretilirken `(a, b)` ters çevrilerek bu yön korunur).
   - Arayüz bağıl açılması `gap_n > 0` (çekme/ayrılma), kapanması `gap_n < 0` (basınç/temas) işaretlidir. Goodman dilatasyonlu kaymada plastik açılma normal sıkışmayı artırır: `sn = sn_tr - dlam * kn * tan_psi`.
   - Gömülü açık poligon uçları (örn. zemin içinde biten palplanş/kazık alt ucu) `insert_interface` sırasında **tekil/mafsallı** kalmalı, kazık ucu altındaki sürekli zemin yırtılmamalıdır. Uç bir katman veya kazı kademesi çizgisine denk gelse de kural aynıdır.
   - Etkin bir arayüz elemanı yalnızca iki yüzü de aktif zemine, aktif kirişe veya arka arkaya bağlı başka bir arayüze dayanıyorsa gerilme aktarır (`DofMap::live_interfaces`). Kazılan taraftaki çıplak duvar yüzü su basıncını doğrudan alır.
   - `Goodman` kayma dayanımı ayrılmaya yaklaşırken sıfıra sürekli iner (`SEPARATION_SLOPE`). Ani düşüş, kohezyonlu arayüzde dengesi olmayan yük seviyeleri bırakır. Dilatasyon ayrılma eşiğinin iki yanında da işler, gerilmede sıçrama olmaz (`goodman_joint`, `rough_joint`). Açık eklemdeki kayma plastiktir; eklem kesmesiz kapanır.
   - Kaya eklemleri zeminin parçasıdır: yeni eklem bütün aşamalarda etkin başlar ve su geçirir. Suyu yalnızca etkin duvar veya kaplama boyunca uzanan arayüz keser.
   - SRF denemelerinde deplasman ve birim deformasyon, sıfırlamalardan öncesini de içerir (`undo_resets`). Yerçekimi azaltılmış dayanımla uygulandığından göçme mekanizmasının çoğu ilk sıfırlamadan önce oluşur.
   - Bir eklem ağının bütün eklemleri tek arayüz adını paylaşır ve bölge ayırmaz. Çizim yalnızca üretim ayarlarını saklar; aynı `seed` her makinede aynı ağı vermelidir.
   - Malzeme durumunun ilk değeri `q[0]` her modelde eşdeğer plastik birim deformasyondur. Kalıcı dayanımı ani olan kayada kırılan nokta aynı yük adımında iyileşmez (`Broken`); yoksa Newton iki durum arasında gidip gelir.
   - `NaN` taşıyabilen sonuç alanları JSON'dan `nan_json` ile okunmalıdır; `serde_json` `NaN`'ı `null` yazar ve geri okumaz.
   - Kirişler çizginin ağdaki asıl düğümlerinde kalır, arayüzler zemine kopya düğüm verir (`remesh`, `hold_interface`). Böylece kesişen destekler çizim sırasından bağımsız olarak düğüm paylaşır.
   - Destek kuvvetleri geçmişe bağlıdır. Deplasman sıfırlama ve kesit rijitliği değişimi (kürlenme) mevcut kuvvetleri değiştirmemelidir (`restart_displacements`, `beam_locked`). Sökülen desteğin geçmişi silinir (`drop_removed_structures`); aynı adla geri gelen destek yenidir.
4. **Eksenel Simetri (`Analysis::Axisymmetric`):** `x = r >= 0` radyal eksen, `y = z` düşey eksendir; tüm sürekli ortam, kiriş, bulon ve denge bütçesi integralleri **radyan başına (`1 rad`)** $r$ ağırlığıyla hesaplanır. Kaplama bir dönel kabuktur: çevresel kuvvet ve moment `ring_stiffness_and_forces` ile eklenir.
   - Süreli aşamada (`Stage::time`) aşırı boşluk suyu basıncı köşe düğümlerinde bilinmeyendir (`coupled.rs`) ve serbestlik dereceleri deplasmanlardan sonra gelir. Gauss noktalarındaki `excess_pore` bu alandan yazılır; iki yol aynı anda çalışmamalıdır.
   - Göçen zemin çok küçük zaman adımlarıyla ilerlemeyi sürdürebilir; `MOST_PARTS` sınırı bunu göçme sayar.
5. **Deterministik Paralellik ve Çözücü Önbelleği:**
   - `rayon` ile paralel hesaplanan eleman kuvvetleri ve rijitlik matrisleri global vektör/`SparseBuilder` içine **deterministik eleman sırasıyla** indirgenmelidir.
   - Aynı aşama ve `DofMap` içindeki Newton iterasyonlarında `SymbolicCache` (`SymbolicLu<usize>`) yeniden kullanılmalı ve Ruiz iki taraflı matris ölçeklemesi korunmalıdır.
   - Başarısız bir yük adımından sonraki denemede Newton adımı, kalan kuvveti büyütüyorsa kısaltılır (`nonlinear.rs`, `failed`). Kaldırılırsa göçmeye yakın duvar ve tüneller bazı ağlarda çözülmez. Arama yalnızca SRF denemelerinde erken kesilir (`MOST_LOST_IN_TRIALS`); aşama çözümünde de kesmek, yuvarlama farkı kadar oynayan ağlarda takılmaya yol açtı.
6. **Doğrulama Zorunluluğu:** Çözücüye, ağ üreticiye veya veri aktarımına dokunan her değişiklik mutlaka yeni bir birim veya doğrulama testiyle (`verification.rs` ya da ilgili crate içi `#[cfg(test)]`) desteklenmelidir.

---

## 4. Tamamlanan Temel (`P0` + `faer`/`rayon` + `docs/`)

Aşağıdaki altyapı tamamlanmış ve doğrulama testleriyle güvenceye alınmıştır (geriye dönük bozulmamalıdır):

- [x] **Paralel Seyrek Doğrusal Çözücü (`faer` + `rayon`):** 3 geçişli Ruiz matris ölçekleme (`D_r * A * D_c`), COLAMD + süpernodal paralel seyrek LU, Newton iterasyonları boyunca `SymbolicCache`, Hager-Higham tekillik denetimi (`SingularSystem`) ve `static_solver.rs` içinde `rayon` paralel Gauss integrasyonu.
- [x] **Ağ ve Arayüz Topolojisi Düzeltmeleri:** `spade` içinde kesişen kısıt segmentlerinin otomatik bölünmesi (`add_constraint_and_split`), iç poligon çizgilerinde deterministik `BTreeMap` ve baştan sona tutarlı `sa -> sb` kenar sıralaması, gömülü kazık ucu düğümünün korunması, `InterfaceSide::Right` normal yönü düzeltmesi ve kopyalanan sınır düğümlerinin dış `node_sets`/`edge_sets` kümelerine aktarılması.
- [x] **FEM ve Geomekanik Düzeltmeleri:** Goodman arayüz dilatasyon işareti ve pozitif tanımlı tutarlı teğet matrisi; aşama içi birikimli (incremental) alt adım plastisitesi (`SubstepState`); `BAR2`/`BOND4`/`TENDON3`/`Goodman` kalıcı plastik tarihçesi; Hoek-Brown 1B analitik kenar dönüşü, tepe koni kontrolü ve `1/F` eşdeğer kayma SRF azaltması (`sigci` ve `mi` ortak ölçekleme); `MCC` sığ çekme kesmesi ve Borja-Lee teğet kuplajı; çok katmanlı `K0Field` gerçek yüzey profili integrasyonu ve SRF sırasında `k0` kilidi; aktif kazı yüzeylerinde göllenmiş su yükü (`add_submerged_boundary_pressure`) ve aşamalı sızmada pasif arayüz su yükü sürekliliği (`solve_seepage_staged`).
- [x] **CAD, `.tlproj` ve GUI Temel Düzeltmeleri:** `.tlproj` içinde tam `ProjectBundle` (`Drawing` + `Model` + `SolveResult` + `SrfResult`) kaydı; özel poligonlarda otomatik dış kenar sınıflandırması (`auto_classify_polygon_edges`); CAD yapı elemanlarının (`liner`, `pile`, `bolt`) otomatik `Model` bağlantısı (`populate_missing_structure_specs`); `GaussOrder::High` uyumlu `spr_stress`; 60 FPS `PostCache`; deforme koordinatlarda akma (`✕`/`○`), asal gerilme ve sınır şartı çizimi; değişiklik öncesi CAD `Undo` kaydı, imlece yakınlaştırma (zoom-to-cursor) ve çözüm sırasında düzenleyici kilidi.
- [x] **Belge Ağacı Yenilemesi:** Eski Python/PySide6 belgelerinin temizlenip güncel TensoLyth mimarisine göre `README.md` ve `docs/*.md` yapısının kurulması.

---

## 5. Yapılacaklar — Faz P1: RS2 Modeler ve Düzlemsel Topoloji (CAD / GUI İş Akışı)

RS2'nin en güçlü yanı sınır çizgilerinden otomatik bölge çıkaran düzlemsel topoloji motoru ve tuval üzerinden doğrudan atama iş akışıdır.

### P1.1 Otomatik Düzlemsel Çizge (PSLG / DCEL) Bölgeleme Motoru
*Dosyalar:* `crates/tensolyth-mesh/src/planar.rs`, `crates/tensolyth-mesh/src/mesher.rs`, `crates/tensolyth-cad/src/regions.rs`, `crates/tensolyth-cad/src/transfer.rs`

- [x] **Yarı-Kenar (Half-Edge / DCEL) Düzlemsel Bölgeleme Katmanı:**
  - *External Boundary*, *Material Boundary*, *Excavation Boundary*, *Stage/Split Boundary* ve *Joint/Fault* çizgilerinin tüm segment-segment kesişimlerini ve T-birleşimlerini geometrik toleransla hesaplayıp alt segmentlere bölen bir PSLG düzenleyici (planar arrangement) yaz.
  - Düzlemsel çizgedeki en küçük kapalı yüzleri (minimal closed faces) otomatik olarak ayrı `region_id` bölgelerine dönüştür (`DrawSplitLine` ile çizilen bir katman veya kazı kademesi çizgisi poligonu gerçekten iki ayrı atanabilir bölgeye bölsün).
  - Kısmen örtüşen poligonlarda bozulan alan-sıralı ağırlık merkezi (`point_in_polygon`) sınıflandırmasını, doğrudan DCEL yüz kimliğiyle değiştir.
- [x] **Düzenleme Sonrası Bölge Kimliği Koruma:**
  - Yeni bir sınır çizgisi eklendiğinde veya bir köşe sürüklendiğinde, mevcut bölgelerin malzeme ve aşama kazı atamalarını iç tohum noktası (interior seed point) / alan örtüşmesi üzerinden yeni alt yüzlere otomatik miras aktar.

### P1.2 Kalıcı Alt Aşama Sekmeleri (Stage Tabs) ve Çözüm Öncesi Canlı Tuval
*Dosyalar:* `crates/tensolyth-gui/src/stage_bar.rs`, `crates/tensolyth-gui/src/stage_canvas.rs`, `crates/tensolyth-gui/src/main.rs`

- [x] **Her Zaman Görünür Alt Aşama Çubuğu:**
  - `main.rs` içinde yalnızca `self.result.is_some()` iken görünen aşama sekmelerini pencerenin alt kısmında hem `CAD Modeler` hem `Mesh & Results` modlarında kalıcı hale getir (`+ Yeni Aşama`, sağ tıkla `Aşamayı Kopyala`, `Sil`, `Yeniden Adlandır`, `Sıra Değiştir`).
  - `app.selected_stage` ile `editors.selected_stage_idx` durumlarını tek bir global aktif aşama indeksinde birleştir.
- [x] **Çözüm Öncesi Aşamalı Tuval Görselleştirmesi:**
  - Aktif aşama sekmesi değiştiğinde çözüm beklenmeden tuval üzerinde:
    - Bölgelerin o aşamadaki malzeme dolgu renklerini ve malzeme/bölge etiketlerini göster.
    - O aşamada kazılmış (`active_regions` dışında kalan) bölgeleri boşluk veya kesikli hayalet sınır olarak çiz.
    - O aşamada aktif olan kaplama (`Beam2`), bulon/ankraj, arayüz, mesnet sembolleri, yayılı/tekil yük okları ve aktif piezometrik çizgiyi canlı olarak çiz; henüz kurulmamış destekleri soluk/gizli göster.

### P1.3 Tuval Üzerinden Doğrudan Seçim ve Atama (Pick-on-Canvas)
*Dosyalar:* `crates/tensolyth-cad/src/boundary.rs`, `crates/tensolyth-gui/src/assign.rs`, `crates/tensolyth-gui/src/main.rs`; fare/klavye testleri `crates/tensolyth-gui/src/canvas_tests.rs`

- [x] **Tıklayarak / Boyayarak Malzeme ve Kazı Atama:**
  - Sol/sağ panelde aktif malzeme fırçası (veya `Excavate` fırçası) seçip tuvaldeki bölgelere tek tıkla ya da pencere seçimiyle atama modu ekle.
  - Tuvalde bir bölgeye sağ tıklandığında açılan bağlam menüsünden `Assign Material`, `Excavate in Stage N` ve `"Bu aşama ve sonraki tüm aşamalara uygula"` seçeneklerini sun.
- [x] **Tuvalden Kenar / Köşe Seçerek Sınır Şartı ve Yük Atama:**
  - Soyut `edge_set` açılır listelerine bağımlılığı kaldır: kullanıcının tuval üzerinde tekil sınır segmentlerini, zincirleme kenarları veya köşe düğümlerini tıklayarak / kutu içine alarak seçmesini sağla.
  - Seçilen kenar/köşelere doğrudan `Free`, `Fixed X`, `Fixed Y`, `Fixed XY` mesnetleri, yayılı yükler (`qn`, `qt` ve aşama bazlı yük çarpanı) ile sızma sınır şartları (`Head`, `Flux`, `Seepage Face`) ata.
  - `editors.rs` içinde mevcut sızma sınır şartlarını (`Head`, `Flux`, `Seepage Face`) listeleme, düzenleme ve silme arayüzünü tamamla.
- [x] **Tuval Üzerinde Etkileşimli Piezometrik Çizgi Çizimi:**
  - Su tablasını metin kutusuna `(x, y)` yazmak yerine doğrudan tuval üzerinde çoklu kırıklı çizgi (`DrawPiezoLine`) olarak çizme ve köşe noktalarını sürükleyerek düzenleme aracı ekle.

### P1.4 Çok Kademeli NATM Tünel, Birleşik Ankraj/Bulon ve Hazır Model Alanlarının Bağlanması
*Hedef dosyalar:* `crates/tensolyth-cad/src/tunnel.rs`, `crates/tensolyth-cad/src/natm.rs`, `crates/tensolyth-cad/src/lib.rs`, `crates/tensolyth-gui/src/editors.rs`

- [x] **Çok Kademeli NATM Tünel Kazısı ve Otomatik Kaplama** (`crates/tensolyth-cad/src/natm.rs`)**:**
  - `TunnelSection` içinde tanımlı olup henüz kullanılmayan `parts` (`1..=3`), `heading_level` ve `invert_level` alanlarını devreye alarak tünel kesitini otomatik olarak **Üstyarı (Top Heading)**, **Altyarı (Bench)** ve **Radye (Invert)** bölgelerine böl.
  - Tünel tasarımcısına `"Çevreye Kaplama (Beam2) + Arayüz Ekle"` ve `"Kademeli NATM Aşamalarını Otomatik Oluştur (Gevşeme + Püskürtme Beton Kürlenmesi)"` seçeneklerini ekle.
  - `LiningSystem::to_liner_spec()` içinde şu an kullanılmayan `cover` (paspayı / çelik iksa eksantrikliği) parametresini paralel eksen teoremiyle kompozit `EI` hesabına dahil et.
- [x] **Birleşik CAD Bulon / Ankraj (Grouted Bolt & Tieback) Aracı** (`crates/tensolyth-cad/src/bolts.rs`)**:**
  - `CadBolt` yapısına bulon tipi (`EndAnchoredBar2`, `FullyBondedBond4`, `AnchoredTiebackTendon3Bond4`), serbest boy / kök boyu oranı (`bond_ratio` veya `bonded_length`), öngerme (`pretension`) ve `BoltSpec` grup adı ekle.
  - Tekil ankrajlar, bulon dizileri (`BoltPattern`) ve radyal tünel bulonları için serbest boyda `Tendon3` + kök boyunda ağla uyumlu `Bond4` zincirini otomatik üret.
- [x] **Özel Kaya Eklemi / Tek Taraflı Arayüz Çizim Aracı (`DrawJoint`):**
  - Kazık (`Beam2` + çift taraflı arayüz) dışında, kiriş içermeyen saf süreksizlik/fay/kaya eklemi (`insert_interface` `Both`) ve istinat duvarı sırtı için tek taraflı (`Left` veya `Right`) arayüz çizim aracını CAD araç çubuğuna ekle.
- [x] **Veri Modelinde Hazır Olup GUI'de Eksik Olan Ayarların Açılması (`editors.rs`):**
  - **Başlangıç Gerilmesi (`InitialStress`):** `K0Field` için manuel `k0` ve `surface_y`, `Field` için tam `(sxx, syy, szz, txy)` tensörü, `Gravity` için malzeme bazlı `MaterialSpec.k0` ve başlangıç yeraltı suyu (`initial.water`) seçimi.
  - **Aşama Bazlı Kaplama Kürlenmesi:** Her aşamada yeni veya mevcut kaplamalar için püskürtme beton yaşlanma yüzdesi / aşama bazlı `LinerSpec` rijitlik çarpanı.
  - **Koordinat Tabanlı Tekil Yük (`PointLoad`):** Ham düğüm numarası (`usize`) yerine `(x, y)` koordinatına bağlı, yeniden ağlamada kaybolmayan tekil kuvvet (`fx, fy`) aracı ve editörü.
  - **Ağ ve Sızma Ayarları:** Eleman tipi seçimi (`T3`, `T6`, `Q4`, `Q8`), kazı/yapı çevresi mesafeye bağlı kademeli ağ yoğunlaştırma (`DistanceSize`), van Genuchten doymamış akış parametreleri (`alpha`, `n`, `k_rel_min`) ve `GaussOrder` seçimi.

### P1.5 CAD Hassasiyeti, Gelişmiş OSNAP, Ortak Undo/Redo ve DXF Genişletmesi
*Dosyalar:* `crates/tensolyth-cad/src/snap.rs`, `edit.rs`, `dxf_exchange.rs`; `crates/tensolyth-gui/src/canvas_edit.rs`, `project_file.rs`, `cad_tools.rs`

- [x] **Gelişmiş Yakalama (OSNAP) Modları ve Görsel İpuçları:**
  - Yalnızca köşe yakalayan mevcut `snap_point` fonksiyonuna **Kenar Üzeri (Nearest Edge)**, **Orta Nokta (Midpoint)**, **Kesişim (Intersection)**, **Diklik (Perpendicular)**, bulon uç noktaları ve aktif çizimin başlangıç noktası (`draft_pts[0]`) yakalamalarını ekle.
  - Yakalanan nokta tipine göre tuvalde görsel OSNAP sembolü (kare: uç, üçgen: orta nokta, çarpı: kesişim, kum saati: kenar üzeri) çiz.
- [x] **Kapsamlı Tuval Düzenleme ve Poligon Geçerliliği:**
  - `SelectDrag` modunda yalnızca poligon köşelerini değil; `CadLine` (kaplama/kazık/bölme çizgisi) köşelerini, `CadBolt` baş/uç noktalarını ve `RefinementZone` dikdörtgenlerini de seçme, sürükleme ve `Delete` tuşuyla silme desteği ekle.
  - Köşe sürükleme sırasında poligon kenarlarının birbirini kesmesini (self-intersection) engelle.
- [x] **Kalıcı Komut Satırı, Birleşik Undo/Redo ve Proje Kayıt Akışı:**
  - Sağ altta odak kaybetmeyen RS2 tarzı koordinat/komut giriş satırı (`x,y`, `@dx,dy`, `u` son noktayı geri al, `c` veya `close` poligonu kapat).
  - (Tamamlandı: `Drawing` ve `Model` değişikliklerini birlikte kapsayan `Undo` / `Redo`, `crates/tensolyth-gui/src/history.rs`.) Pencere başlığında kaydedilmemiş değişiklik (`*`) göstergesi, `Save` (`Ctrl+S`) / `Save As` (`Ctrl+Shift+S`) ayrımı ve kapatırken kaydetme uyarısı.
- [x] **Genişletilmiş DXF İçe ve Dışa Aktarım:**
  - `import_dxf` içine klasik `POLYLINE`, `ARC`, `CIRCLE`, `SPLINE` varlıkları ile `LwPolylineVertex.bulge` yay ayrıklaştırmasını ekle.
  - DXF katman isimlerine göre (`EXTERNAL`, `MATERIAL`, `EXCAVATION`, `LINER`, `PILE`, `BOLT`, `JOINT`, `WATER`) varlıkları otomatik olarak ilgili CAD nesne tipine dönüştür ve `export_dxf` çıktısında aynı katman yapısını koru.

---

## 6. Yapılacaklar — Faz P2: RS2 Interpret (Görselleştirme, SRF Kayma Mekanizması ve Raporlama)

### P2.1 GPU Batch Yumuşak Kontur Çizimi (`egui::epaint::Mesh`) ve Ölçek Kontrolleri
*Dosyalar:* `crates/tensolyth-gui/src/contour.rs`, `crates/tensolyth-post/src/recovery.rs` (`StressSign`)

- [x] **Tek Çizim Çağrılı (Single-Batch) Alt-Üçgen Kontur Motoru:**
  - Eleman başına tek düz renk çizen `Shape::convex_polygon` döngüsünü kaldırıp tüm aktif elemanları tek bir `egui::epaint::Mesh` içinde GPU'ya gönder (`T3` -> 1 üçgen, `T6` -> 4 alt üçgen, `Q4` -> 2/4 alt üçgen, `Q8` -> 6/8 alt üçgen; köşe düğümlerinde 1B renk haritası UV koordinatı veya Gouraud renk interpolasyonu).
- [x] **Renk Haritaları, Kesikli Bantlar ve Sabit Ölçek Kilidi:**
  - Algısal olarak dengeli renk paletleri (**Turbo**, **Viridis**, **Coolwarm**, **Blues** su basıncı için, **Jet/Rainbow** klasik RS2 uyumu için) ekle.
  - Sürekli geçiş (smooth) yanında **ayrık kontur bantları (stepped iso-bands)** ve **eşdeğer kontur çizgileri (iso-contour lines)** çizim modlarını ekle.
  - Aşamalar arasında geçiş yaparken renk ölçeğinin kaymaması için **Özel / Tüm Aşamalar Sabit Min-Max Ölçek Kilidi** ekle.
  - Gerilme gösterimi için **Geoteknik Basınç-Pozitif ($\sigma_1 \ge \sigma_3$, sıkışma `+`)** ve **Mekanik Çekme-Pozitif** geçiş anahtarı ekle.

### P2.2 SRF Kritik Göçme Mekanizması ve SRF–Deplasman Eğrisi
*Dosyalar:* `crates/tensolyth-fem/src/srf.rs`, `static_solver.rs` (`KeptStrength`), `nan_json.rs`; `crates/tensolyth-gui/src/srf_window.rs`; testler `crates/tensolyth-fem/tests/srf_and_strain.rs`

- [x] **Kritik SRF `StageResult` Kaydı ve Görselleştirmesi:**
  - `SrfResult` içinde yalnızca `u_safe` vektörünü değil, kritik `SRF` yakınsama noktasındaki tam `StageResult`'ı (gerilmeler, plastik bayraklar, maksimum kayma birim deformasyonu, yapısal kuvvetler) sakla ve Interpret ekranında **"Critical SRF State"** sekmesi olarak görselleştir.
- [x] **Canlı SRF İlerlemesi ve `SRF vs. Max Displacement` Grafiği:**
  - Arka plan SRF çözücüsünden her deneme (`SrfTrial`) tamamlandıkça GUI'ye canlı ilerleme bildirimi gönder.
  - `egui_plot` ile RS2'nin standart **SRF – Maksimum Deplasman** eğrisini (yakınsayan noktalar yeşil, yakınsamayan/göçen noktalar kırmızı, kritik SRF düşey kesikli çizgi) çiz.
  - GUI üzerinden `SrfOptions` parametrelerini (`f_min`, `f_max`, tolerans, maksimum iterasyon) ve **SSR Arama Bölgesi / Hariç Tutulan Malzemeler** ayarını düzenlenebilir yap.

### P2.3 Eksik Kontur Alanları ve Deforme Görünüm Katmanları
*Dosyalar:* `crates/tensolyth-fem/src/materials/` (`ConstitutiveModel::strength_factor`), `crates/tensolyth-post/src/recovery.rs`, `crates/tensolyth-gui/src/stage_canvas.rs` (`paint_undeformed`)

- [x] **Strength Factor (Dayanım Faktörü) Konturu:**
  - Her düğüm/Gauss noktasında mevcut gerilme durumunun malzeme akma zarfına oranını (`MohrCoulomb`, `DruckerPrager`, `HoekBrown`, `MCC` için kapasite / talep oranı, RS2 `Strength Factor`) hesaplayan kontur alanı ekle.
- [x] **Toplam Gerilme ve Birim Deformasyon Konturları:**
  - Efektif gerilmelerin yanında **Toplam Gerilme** (`Sxx_tot`, `Syy_tot`, `S1_tot`, `S3_tot`) konturlarını ekle.
  - Birim deformasyon konturlarını (`exx`, `eyy`, hacimsel `ev` ve şev/tünel kayma bandını en net gösteren **Maksimum Kayma Birim Deformasyonu $\gamma_{\max}$**) ekle.
- [x] **Deforme Olmamış Hayalet Sınır (Undeformed Ghost Outline):** (Konturların üstüne çizilir; arkada kalsaydı tünele doğru kapanan zemin çizgiyi örterdi.)
  - `deform_scale > 0` iken başlangıçtaki kazı ve dış sınır hatlarını ince gri referans çizgisi olarak göster.

### P2.4 Yapısal Diyagramlar, M-N / V-N Destek Kapasite Zarfları ve Yeraltı Suyu Katmanları
*Dosyalar:* `crates/tensolyth-post/src/bolts.rs`, `capacity.rs`, `flow.rs`, `contact_audit.rs`; `crates/tensolyth-gui/src/result_layers.rs`, `capacity_window.rs`; testler `crates/tensolyth-fem/tests/groundwater_flow.rs`, `cad_anchor.rs`, `shotcrete_curing.rs`

- [x] **Bulon/Ankraj ve Arayüz Tuval Diyagramları:**
  - Tuval üzerinde `Bar2`, `Bond4` ve `Tendon3` elemanları boyunca eksenel çekme kuvveti dağılımını, aderans kayma gerilmesini (`Bond4` çevre kayması) ve akmaya ulaşan segmentleri renk/kalınlık diyagramı olarak çiz; seçilen bulon için `Mesafe - Eksenel Kuvvet / Aderans Gerilmesi` grafiği aç.
  - `Iface4`/`Iface6` arayüzleri boyunca normal basınç (`sig_n`), kayma gerilmesi (`tau`), plastik kayma miktarı ve ayrılma (`gap_n`) diyagramlarını hem tuval üzerinde hem de `egui_plot` eğrisi olarak göster.
- [x] **M-N ve V-N Destek Kapasite Zarfları (Support Capacity Plots):**
  - Püskürtme beton / betonarme kaplama ve çelik iksa kesitleri için eksenel kuvvet – eğilme momenti (**M-N**) ve eksenel kuvvet – kesme kuvveti (**V-N**) etkileşim diyagramlarını (`FS = 1.0, 1.2, 1.5, 2.0` güvenlik katsayısı zarflarıyla birlikte) `egui_plot` üzerinde çiz ve seçili aşamadaki tüm `Beam2` iç kuvvet noktalarını zarf üzerine işaretle.
- [x] **Yeraltı Suyu Görselleştirme Katmanları:**
  - **Freatik Yüzey ($p = 0$ Su Tablası Eğrisi):** Sızma veya piezometrik analiz sonucunda $p = 0$ eşdeğer eğrisini mavi/camgöbeği çizgi ve su tablası üçgen sembolüyle tuval üzerinde çiz.
  - **Darcy Akış Hızı Vektörleri ve Eşpotansiyel Çizgiler:** Sızma çözümünden eleman/düğüm Darcy hız vektörlerini ($\mathbf{q} = -k_r(h)\mathbf{K}\nabla h$) kurtarıp oklarla göster.
  - **Debi Kesiti (Discharge Section):** Kullanıcının çizdiği bir kesit doğrusu boyunca toplam sızma debisini ($Q$ [`m^3/s/m`]) sayısal olarak integre edip tuval üzerinde etiketle.

### P2.5 Gelişmiş Sorgulama (Query) ve Dışa Aktarım / Raporlama
*Dosyalar:* `crates/tensolyth-post/src/inspection.rs`, `surface.rs`, `palette.rs`; `crates/tensolyth-io/src/vtk_export.rs`, `result_blocks.rs`, `project_zip.rs`, `figure.rs`, `report.rs`; `crates/tensolyth-gui/src/data_tips.rs`, `snapshot.rs`; `crates/tensolyth-cli/src/main.rs`; testler `crates/tensolyth-io/tests/files.rs`

- [x] **Anlık Veri İpucu (Hover Data Tips) ve Çok Kırıklı Sorgu Hattı:**
  - Sonuç ekranında fare ağ veya yapı elemanı üzerinde beklediğinde anlık koordinat, malzeme adı, aktif kontur değeri, kiriş `N/V/M`, bulon `T` veya arayüz gerilmesini araç ipucu (tooltip) olarak göster.
  - İki noktalı düz `Query Line` aracını çok segmentli kırıklı çizgiye (polyline query) ve tek tıkla kazı/tünel çevresi boyunca sorgulamaya genişlet; tek bir noktanın tüm aşamalar boyunca değişimini çizen **Aşama Tarihçesi (Stage History Plot)** ekle.
- [x] **Tam Kapsamlı VTU / `.pvd`, Sıkıştırılmış `.tlproj` ve CLI Çıktıları:**
  - `export_vtu` çıktısına yapısal elemanları (`Beam2`, `Bar2`, `Bond4`, `Tendon3`, `Iface4`, `Iface6`), 6 bileşenli 3B gerilme tensörünü ve tüm aşamaları ParaView'da zaman serisi olarak açan `.pvd` koleksiyon dosyasını ekle; bulon/ankraj sonuçları için `export_bolts_csv` yaz.
  - `tensolyth-cli` içine `--stage <N>` / `--all-stages` VTU çıktısı ve `srf --vtu` kritik göçme mekanizması dışa aktarımını ekle.
  - 20.000+ elemanlı çok aşamalı modellerde `.tlproj` boyutunu ve açılış süresini küçültmek için büyük sonuç dizilerini (`results` ikili tensör blokları) JSON metni yerine sıkıştırılmış ikili (binary) bölüm olarak sakla (eski JSON `.tlproj` okuma uyumluluğunu koruyarak).
- [x] **Yüksek Çözünürlüklü Görsel ve RS2 `InfoViewer` Raporu:**
  - Tuvali ölçek çubuğu, başlık bloğu ve renk lejantıyla birlikte yüksek çözünürlüklü `PNG` / `SVG` ve kontur çizgili `DXF` olarak dışa aktar.
  - `report.rs` HTML raporunu tüm malzeme tabloları, aşama sıralaması, yapısal kesit özellikleri, çözücü yakınsama özeti, aşama denge bütçeleri, ekstremum tabloları, gömülü SVG diyagramlar ve kritik SRF özetiyle tam bir **InfoViewer** mühendislik raporuna dönüştür.

---

## 7. Yapılacaklar — Faz P3: İleri Geomekanik, 2B Kuple Biot Konsolidasyon, Ağlama ve Test/CI

### P3.1 Gerçek 2B Kuple Biot Konsolidasyon (`u-p`) ve Zamana Bağlı (Transient) Sızma
*Dosyalar:* `crates/tensolyth-fem/src/coupled.rs`, `seepage.rs`, `pore.rs`, `nonlinear.rs`, `static_solver.rs`; `crates/tensolyth-model/src/stages.rs` (`StageTime`), `materials.rs` (`Suction`); testler `crates/tensolyth-fem/tests/time_dependent.rs`

- [x] **2B Kuple Hidromekanik Biot Konsolidasyon Çözücüsü:**
  - Bağımsız 1B analitik Terzaghi hesaplayıcısının ötesine geçerek, aşamalara gerçek zaman süresi ($\Delta t$) ekle ve LBB kararlı karma deplasman–boşluk suyu basıncı elemanlarıyla (`T6P3` ve `Q8P4`) monolitik veya kararlı kademeli 2B Biot konsolidasyon denklemlerini çöz.
  - Drenajsız sıkışmazlık (`Undrained` $\nu \to 0.5$) altında `T3` için F-bar / düğüm bazlı karma hacimsel stabilizasyon ve `Q8` için azaltılmış $2 \times 2$ integrasyon seçeneği ekle.
- [x] **Zamana Bağlı (Transient) ve Anizotropik Doymamış Sızma:**
  - Özgül depolama ($S_s$) ve van Genuchten su tutma eğrisi türevi $C(\psi) = \partial\theta/\partial\psi$ ile zamana bağlı sızma (ani rezervuar su çekilmesi / rapid drawdown) çözücüsü ekle.
  - Eğik anizotropik permeabilite tensörü ($K_1, K_2, \theta$), doymamış matrik emme kayma dayanımı katkısı ($\phi^b$ veya Bishop $\chi$), kaplama/arayüzler için geçirgen/geçirimsiz (`impermeable liner`) bayrağı ve dren (`Drain`) sınır şartlarını ekle.

### P3.2 RS2 İleri Zemin, Kaya ve Eklem Bünye Modelleri + Eklem Ağları (DFN)
*Dosyalar:* `crates/tensolyth-model/src/materials.rs`; `crates/tensolyth-fem/src/materials/` (`surfaces.rs`, `hardening_soil.rs`, `soft_soil.rs`, `softening.rs`, `jointed.rs`, `elastic.rs`), `structural.rs` (`rough_joint`); `crates/tensolyth-cad/src/network.rs`; `crates/tensolyth-gui/src/law_editor.rs`, `network_window.rs`; testler `crates/tensolyth-fem/tests/material_tests.rs`, `advanced_laws.rs`

- [x] **İleri Zemin Modelleri:**
  - Derin kazı ve tünel oturma olukları için **Hardening Soil (`HS` ve küçük birim deformasyonlu `HS-Small`)** modeli ($E_{50}^{\text{ref}}, E_{\text{oed}}^{\text{ref}}, E_{\text{ur}}^{\text{ref}}, m, p^{\text{ref}}$).
  - Yumuşak killer için **Soft Soil / Soft Soil Creep** modelleri.
- [x] **İleri Kaya ve Anizotropi Modelleri:**
  - Gevrek kırılma ve sıkışan kayalar için **Peak-to-Residual (Strain-Softening / Brittle) Genelleştirilmiş Hoek-Brown ve Mohr-Coulomb** modelleri.
  - Tabakalı/şistli kayalar için **Transversely Isotropic (Enine İzotropik) Elastisite** ve **Jointed Rock (Ubiquitous Joints / Yayılı Eklem)** modeli.
- [x] **Barton-Bandis Kaya Eklemi ve Stokastik Eklem Ağı (Joint Network / DFN):**
  - `InterfaceSpec` içine gerilmeye bağlı pürüzlülük ve dilatasyon içeren **Barton-Bandis ($JRC, JCS, \phi_r$)** süreksizlik modelini ekle.
  - CAD katmanına paralel, çapraz eklem takımı, Baecher ve Voronoi tabanlı **Joint Network (DFN)** otomatik süreksizlik ağı üreticisi ekle.

### P3.3 İleri Yapısal Elemanlar, Mesnetler, Yükler ve Arazi Gerilmeleri
*Dosyalar:* `crates/tensolyth-model/src/boundary.rs`, `motion.rs`, `stages.rs`, `materials.rs`; `crates/tensolyth-fem/src/dynamic.rs`, `springs.rs`, `ties.rs`, `pore_rules.rs`, `overburden.rs`, `structural.rs`; `crates/tensolyth-mesh/src/crossing.rs`; `crates/tensolyth-gui/src/conditions.rs`; testler `crates/tensolyth-fem/tests/supports_and_loads.rs`, `reinforcement.rs`, `dynamics.rs`

- [x] **Yapısal Eleman Genişletmeleri:**
  - `Beam2` kaplamalarda elasto-plastik plastik mafsal ($M$-$N$ etkileşim akma yüzeyi) ve çok katmanlı kompozit kaplama (birincil püskürtme beton + çelik iksa + sonradan kurulan iç kaplama) aşamalandırması.
  - Çevre normal gerilmesine ($\sigma'_n$) bağlı sürtünmeli bulonlar (**Swellex / Split Set**), kablo bulonlar (`Cable Bolt`), yalnızca çekme çalışan **Geotekstil / Geogrid** elemanları.
  - Ağ kenarlarına önceden uyma (`edge_set`) zorunluluğu olmadan sürekli ortam elemanlarını serbestçe kesen **ağdan bağımsız gömülü bulon (mesh-independent crossing rock bolt)** kinematiği.
- [x] **Gelişmiş Mesnetler, Dinamik Analiz, Yükler ve Tektonik Arazi Gerilmesi:**
  - Aşamalı (staged) mesnet ekleme/kaldırma, eğik/yüzeye dik kayıcı mesnetler, düğüm yayları ve **Winkler zemin yayları**.
  - Viskoz sönümleyici sınırlar (Lysmer-Kuhlemeyer), serbest alan (free-field) yan sınırlar ve Newmark / HHT-$\alpha$ zamana bağlı dinamik deprem analizi.
  - Üçgen, yamuk (trapezoidal), derinliğe bağlı ve global $(q_x, q_y)$ yönlü yayılı yükler.
  - Malzeme bazlı çoklu piezometrik çizgi ataması ($H_u$ katsayısıyla), $R_u$ boşluk suyu katsayısı ve harici boşluk suyu basıncı grid interpolasyonu.
  - Eğik asal eksenli tektonik arazi gerilmesi ($\sigma_1, \sigma_3, \sigma_z, \theta$, yüzeyde kilitli kalıcı gerilme ve düzlem içi/dışı farklı $K_{0,x} \neq K_{0,z}$) ile kazı bölgesi bazlı çekirdek yumuşatma (**Core Softening / İç Basınç Gevşetmesi**).

### P3.4 İleri Ağ Üretimi (Quad-Dominant, Radyal Ağ ve Ağ Yumuşatma)
*Dosyalar:* `crates/tensolyth-mesh/src/mesher.rs`, `quads.rs`, `arcs.rs`, `radial.rs`, `smoothing.rs`, `quality.rs`; `crates/tensolyth-model/src/mesh.rs` (`jacobian_ranges`)

- [x] **Yapısal Olmayan Dörtgen (`Q4`/`Q8`) ve Radyal Tünel Ağlama:**
  - Serbest poligon bölgelerde üçgen eşleştirmeyle dörtgen ağırlıklı (`Q4` / `Q8`) ağ üretimi ve yuvarlak kesitlerin çevresinde radyal düğüm halkaları.
  - Eğrisel tünel ve kemer sınırlarında `T6`/`Q8` orta-kenar düğümlerinin gerçek yay geometrisine izdüşümü ve tüm Gauss noktalarında Jacobian determinantı doğrulaması (`Mesh::validate()` ve `mesh_quality()`).
  - Açı korumalı Laplacian ağ yumuşatma, kenar çevirme ve basık eleman (sliver) temizleme geçişi.

### P3.5 Crate Bazlı Birim Testleri, Örnek Modeller ve CI Sertleştirmesi
*Dosyalar:* `crates/tensolyth-examples/src/lib.rs`, `crates/tensolyth-cli/src/benchmark.rs`, `.github/workflows/ci.yml`, `rustfmt.toml`, kök `Cargo.toml` (`workspace.lints`); birim testleri her crate'in kendi modüllerinde

- [x] **Tüm Crate'lerde Birim Test Kapsamı:**
  - Bütün crate'lerde modül içi birim testleri var; `tensolyth-core`, `tensolyth-model`, `tensolyth-post`, `tensolyth-io` ve `tensolyth-cli` son eklenenler.
- [x] **Örnek Modeller ve Kantitatif Benchmark Kontrolleri:**
  - `tensolyth-examples/src/lib.rs` içinde `plaxis_dupuit_seepage` örneğine mansap `seepage_faces` tanımını, `rs2_intro_tunnel_trench` örneğine yüzey sürşarj aşamasını ve `rs2_b5_embedded_tieback` palplanş duvarına zemin-duvar `Goodman` arayüzlerini ekle; ayrıca `HoekBrown`, `ModifiedCamClay`, çok katmanlı `K0Field` ve psödo-statik deprem örnekleri oluştur.
  - `tensolyth-cli benchmark` komutuna yalnızca çözümün bitmesini değil, analitik/referans hedef aralıklara uygunluğu (kantitatif tolerans doğrulaması) ve çalışma süresi raporlamasını ekle.
- [x] **CI / Kalite Kapıları (`.github/workflows/ci.yml`):**
  - GitHub Actions iş akışına `cargo fmt --all -- --check`, `cargo clippy --workspace --all-targets -- -D warnings` ve Windows yanında Ubuntu/macOS test matrisini ekle.
