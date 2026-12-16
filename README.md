# VCS Monitor

Beckhoff PLC'den ADS ile kompresör ölçümlerini okur, iki kademeli kompresör harita
hesabını (R1233zd(E), `anaKod/VCS.py`) gerçek zamanlı çalıştırır, sonuçları PLC'ye
geri yazar ve tarayıcıdan izlenebilen bir web paneli sunar. Windows servisi olarak çalışır.

## İndir

**[Son sürümü indir → Releases](https://github.com/TacettinUtkuSuer/compPerfCalc/releases/latest)**

`VCSMonitor-vX.Y.Z.exe` dosyasını indirin. Exe yalnızca `main` dalındaki her
değişiklikte otomatik derlenir. Sürüm numarası dosya adında, web panelinin üst
köşesinde ve Windows "Programlar ve Özellikler" listesinde görünür.

## Kurulum

1. Exe'ye çift tıklayın. Windows yönetici izni ister; servis kurmak için gereklidir.
2. **Web portu** sorulur. İlk kurulumda öneri `8990`'dır, sonraki kurulumlarda
   mevcut port önerilir. Enter varsayılanı kabul eder.
3. Kurulum şunları yapar:
   - `C:\Program Files\VCS Monitor\VCSMonitor.exe` dosyasını kopyalar.
   - `VCSMonitor` adında otomatik başlayan bir Windows servisi oluşturur. Servis çökerse kendini yeniden başlatır.
   - Güvenlik duvarında portu açar.
   - Tarayıcıyı açar.
4. Aynı ağdaki diğer bilgisayarlar `http://<bu-pc-ip>:<port>` adresinden bağlanır.

**Güncelleme:** yeni exe'yi çalıştırıp `[1] Güncelle` seçin. Port ve ayarlar korunur.
**Kaldırma:** exe'yi çalıştırıp `[2] Kaldır` seçin ya da Windows "Programlar ve
Özellikler" listesinden kaldırın.
**Parola yoktur:** ağdaki herkes ASV anahtarını, PLC'ye yazmayı ve ayarları
değiştirebilir. Her değişiklik, yapan bilgisayarın IP adresiyle **Olaylar**
sayfasına yazılır. Erişimi kısıtlamak gerekirse Windows güvenlik duvarı
kuralını yalnızca belirli IP'lere açın.

Ayarlar ve günlükler `C:\ProgramData\VCS Monitor\` klasöründedir (`config.json`, `logs\vcsmon.log`).

### Ön koşullar (PLC tarafı)

- Bu bilgisayarda **TwinCAT ADS router** kurulu olmalı: TwinCAT XAE/XAR veya
  Beckhoff'un ücretsiz "TwinCAT 3 ADS" paketi. pyads, `TcAdsDll.dll`'i kullanır.
- Beckhoff'ta bu bilgisayar için bir **statik rota** tanımlı olmalı. Ayrıca bu
  bilgisayardan Beckhoff'a TCP 48898 erişimi gerekir.
- ADS sembol adı TwinCAT proje adını içermez:
  `PLC1.GVL_VCS.Scope_RPM` → `GVL_VCS.Scope_RPM`.

## İlk ayar (web panel → Ayarlar)

| Alan | Varsayılan |
|---|---|
| AMS NetID | `169.254.108.133.1.1` |
| ADS portu | `852` |
| Girdiler | `GVL_VCS.Scope_RPM`, `Comp_P_Suction`, `Comp_T_Suction`, `Comp_P_Cross`, `Comp_P_Dis`, `Comp_T_Dis` (mutlak bar, °C) |
| Ana çıktılar (LREAL) | `Comp_Stage1/2_Map_mDot`, `Comp_Stage1/2_Map_PR`, `Comp_Stage1/2_Real_mDot` |
| İkincil çıktılar | `Comp_Stage1/2_Corrected_Speed`, `Comp_Stage1/2_Map_Region` (DINT), `Comp_Stage1/2_Efficiency`, `Comp_Bearing_mDot`, `Comp_T_Dis_Predicted`, `Comp_T_Dis_Error` |
| Alarm çıktıları (DINT, varsayılan kapalı) | `Comp_Stage1_Alarm`, `Comp_Stage2_Alarm`: `-2` pompaj alarmı, `-1` pompaj uyarısı, `0` normal, `+1` tıkanma uyarısı, `+2` tıkanma alarmı |

1. Değişken adlarını kontrol edip **Kaydet**'e basın.
2. **Bağlantıyı ve değişkenleri test et** düğmesi PLC'den bir kez okur ve tüm
   sembollerin varlığını ve tipini gösterir. Bu test hiçbir şey yazmaz.
3. Panelde **ASV** anahtarını ayarlayın. ASV PLC'den okunmaz, yalnızca bu
   anahtardan gelir. Son değer hatırlanır.
4. Sonuçlar doğru görünüyorsa **PLC'ye yazma** anahtarını açın. İlk kurulumda kapalıdır.

### PLC'ye ne yazılır?

- **Hesap güncel ise:** etkin olan tüm çıktılar her çevrimde tek bir ADS sum-write
  isteğiyle yazılır.
- **Hesap güncel değilse** (sensör hatası, yakınsamama, bağlantı sorunu):
  - Diğer çıktılar son değerinde kalır.
  - **Harita bölgesi çıktılarına `99` yazılır.** PLC bunu "geçersiz" göstergesi olarak kullanabilir.
  - Panelde gösterilen **tahmini nokta PLC'ye asla yazılmaz.**
- **Bölge kodları:** `0` harita içi, `-1` sol (pompaj tarafı), `+1` sağ (tıkanma
  tarafı), `-2` düşük devir, `-3` yüksek devir, `99` geçersiz.
- **ASV = 1 iken:** varsayılan olarak yazmaya devam edilir, panel "Eğilim" gösterir.
  Ayarlardan kapatılabilir.

## Gerçek zaman ve performans

- **Çevrim:** PLC oku (tek sum-read) → çöz → PLC'ye yaz (tek sum-write). Her
  çevrim PLC'deki en güncel değeri okur, kuyruk birikmez. Sembol bilgisi bir kez
  alınır, böylece çevrim başına yalnızca 2 ADS isteği olur ve PLC'ye yük binmez.
- **Takip modu:** orijinal kod her çevrimde tüm olası çözümleri yaklaşık 340
  fonksiyon çağrısıyla arıyordu. Artık son çözümden devam ediliyor. Tam arama
  saniyede bir, girdiler belirgin değişince veya bir belirsizlik olduğunda yapılır.
  - Sonuçlar orijinalle sayısal tolerans içinde aynıdır (`tests/test_estimator.py`).
  - Tipik çözüm süresi yaklaşık 20 ms'den yaklaşık 0,8 ms'ye iner.
- **Minimum çevrim aralığı:** iki çevrim başlangıcı arasındaki en kısa süre.
  PLC'yi ve CPU'yu yormamak için bir üst hız sınırıdır. **Performans** sayfası
  ölçülen sürelerden güvenli değeri önerir ve tek tıkla uygulatır.
- **Windows ayarları:** servis yüksek öncelikle ve 1 ms zamanlayıcı çözünürlüğüyle çalışır.

## Web panel

| Sayfa | İçerik |
|---|---|
| **Panel** | ASV anahtarı, hesap durumu, PLC yazma anahtarı, iki kademenin ana değerleri, pompaj bölgesi ve pompaja PR payı, canlı kompresör haritaları (son 60 sn izi, güvenli/kontrol/pompaj hatları), PLC girdileri. Pencereye ölçeklenir, kaydırma gerekmez. |
| **Grafikler** | 1/5/10 dk zaman serileri. Düzenlenebilir: grafik ekle/sil/sırala, seriler, Y ekseni, boyut, sütun sayısı |
| **Performans** | ADS okuma/yazma, çözüm (takip/tam arama), çevrim süreleri (ortalama/p50/p99/en kötü), önerilen aralık |
| **Ayarlar** | bağlantı kaynağı, değişken eşleme, çevrim ayarları, sürüm bilgisi |
| **Olaylar** | bağlantı kopması, PLC durum değişimi, ayar değişiklikleri |

Panel internete ihtiyaç duymaz. Tüm dosyalar exe'nin içindedir.

### Bağlantı kaynağı (Ayarlar)

| Kaynak | Girdiler | Çıktılar |
|---|---|---|
| **PLC (ADS)** | PLC'den okunur | PLC'ye yazılır (yazma açıksa) |
| **Simülasyon → PLC** | sentetik (32000 rpm civarı) | ADS ile **gerçek PLC'ye** yazılır (yazma açıksa) |
| **Simülasyon** | sentetik | hiçbir yere yazılmaz |

**Simülasyon → PLC**, kompresör çalışmadan PLC tarafını denemek içindir: ADS
rotası, çıktı değişkenleri ve PLC'deki işleme mantığı gerçek bağlantı üzerinden
sınanır. Dikkat: bu modda PLC'ye yazılan değerler gerçek ölçüme dayanmaz.

### Kontrol hatları ve pompaj bölgesi

Kademe başına güvenli, kontrol ve pompaj hatları
`vcsmon/data/Stage1_and_2_Lines.txt` dosyasından okunur. Panel çalışma
noktasının bölgesini gösterir:

| Gösterge | Anlamı |
|---|---|
| Güvenli bölge | nokta güvenli hattın sağında |
| Güvenli hat aşıldı | güvenli ile kontrol hattı arasında |
| Kontrol hattı aşıldı | kontrol ile pompaj hattı arasında |
| Pompaj hattı aşıldı | pompaj hattının solunda / üstünde |

**Pompaja PR payı** = (aynı debide pompaj hattı PR'ı − çalışma PR'ı) / çalışma PR'ı × 100.
Hat dosyası değişirse aynı biçimde yeni dosya konup exe yeniden derlenir.

**Tıkanma hattı** = harita hız eğrilerinin sağ uçları (haritada mor kesik çizgi).
**Tıkanmaya debi payı** = noktanın düzeltilmiş devrindeki eğrinin sağ ucuna kalan debi
payı [%]; negatifse hat aşılmıştır. Panelde "Pompaj · tıkanma" olarak iki pay birlikte görünür.

### Pompaj ve tıkanma alarmları

| Seviye | Koşul |
|---|---|
| Pompaj alarmı (−2) | pompaj hattı aşıldı |
| Pompaj uyarısı (−1) | kontrol hattı aşıldı |
| Tıkanma uyarısı (+1) | tıkanmaya debi payı < *Tıkanma uyarı payı* (varsayılan %5) |
| Tıkanma alarmı (+2) | tıkanma hattı aşıldı |

- Seviye, durum *Alarm gecikmesi* (varsayılan 1 sn) boyunca sürerse yükselir; düzelme
  3 sn sürünce kendiliğinden kalkar (onay gerekmez). Nokta yoksa son seviye 5 sn tutulur,
  sonra "bilinmiyor" olur.
- Gösterim: üst çubukta alarm düğmesi, kart ve harita çerçevesi (sarı uyarı, kırmızı
  alarm), Olaylar sayfasına giriş, kayıtta `K1/K2 alarm` sütunu. Alarmda tarayıcı her
  3 sn'de bir ses çıkarır; alarm düğmesine tıklayınca susar (Ayarlar'dan kapatılabilir).
- Hesap geçersizken tahmini nokta kullanılır; olay metninde "(tahmini nokta)" yazar.
- Alarmlar yalnızca bildirimdir; vana ya da güvenlik kararı vermez. PLC'ye yazmak için
  Ayarlar → Çıktı değişkenleri tablosunda alarm satırlarını açın.

### Hesap geçersizken tahmini nokta

Hesap geçersiz olduğunda bile mümkünse haritada **kesik çizgili içi boş halka** ile
tahmini bir nokta gösterilir; hata metni de durur, kart değerleri italik ve "tahmini"
etiketlidir. Bu değerler PLC'ye yazılmaz.

| Durum | Tahmin |
|---|---|
| Emiş/basma kızgın buhar değil (`NOT_SUPERHEATED`, örn. sensör konumu) | Sıcaklık doyma + 0,5 K kabul edilip tam hesap yapılır |
| Diğer hatalar (yakınsamama, harita dışı, süre aşımı…) | Haritadan kaba tahmin: statik basınç oranı ve devirden debi; nokta pompaj hattının solundaysa hız eğrisinin sol ucuna konur |
| Sensör hatası, durmuş kompresör, basınç tablo dışında, basınç sırası yanlış, PR ≤ 1 | Nokta gösterilemez |

### Ekran düzeni ve yazı boyutu

Arayüz bir HMI ekranı gibi sabit bir yüzeyde yerleşir ve pencereye orantılı
ölçeklenir. Kartlar sabit boyutludur: değerler, durum kodları veya hata mesajları
değişince hiçbir kart kımıldamaz. Panel ve Grafikler hiçbir ekranda kaydırma
gerektirmez.

- Tarayıcı yakınlaştırmasına (Ctrl +/−) gerek yoktur. Yapılsa bile düzen aynı kalır.
  Böylece aynı adresteki diğer uygulamaların yakınlaştırması etkilenmez.
- Sağ üstteki **A− / A+** düğmeleri yazı ve ekran boyutunu ayarlar (%80–145).
  Seçim o bilgisayarın tarayıcısında saklanır. Yüzdeye çift tıklamak %100'e döndürür.
  İçerik sığmayacaksa büyütme kendiliğinden sınırlanır.
- Dar veya dikey ekranlarda (telefon, dikey tablet) normal kaydırmalı düzen kullanılır.

### Grafikler sayfasını düzenleme

**Düzenle** düğmesiyle düzenleme moduna geçilir. Değişiklikler hemen kaydedilir.

- **Sütun** (1–4) ve **zaman penceresi** (1/5/10 dk) araç çubuğundan seçilir.
- Her grafikte **‹ ›** sırayı değiştirir, **⚙** düzenleme penceresini açar, **✕** grafiği siler.
- Düzenleme penceresinde şunlar ayarlanır:
  - başlık;
  - seriler: en fazla 6; girdiler, iki kademenin sonuçları, pompaj payı, yatak debisi ve çözüm süresi arasından seçilir;
  - Y ekseni: otomatik, sıfırdan veya sabit alt/üst sınır;
  - genişlik (1–4 sütun) ve yükseklik (1–3 satır).
- **+ Grafik ekle** yeni grafik ekler, **Varsayılana dön** ilk düzene döndürür.
- Farklı birimdeki seriler aynı grafiğe konursa uyarı çıkar. Tek eksende okunması zor olduğu için ayrı grafikler önerilir.

Düzen sunucuda (`config.json`) saklanır. Bu yüzden ağdaki tüm bilgisayarlarda aynı görünür,
güncellemeden sonra da korunur. Grafikler her zaman ekrana sığar.

### Harita davranışı

Kompresör haritaları yalnızca **geçerli** çalışma noktalarını çizer. Hesap geçersizken
(bağlantı yok, basınç tablo dışında, kompresör duruyor vb.) nokta çizilmez, eksenler
bozulmaz, debi ekseni 0'ın altına inmez ve haritanın altında nedeni yazılır
(ör. "Geçersiz: Emiş basıncı 0 barA, tablo aralığı 0,05–29,7 barA"). İz, geçersizlik
3 saniyeden uzun sürerse silinir; kısa kesintilerde kalır.

Her haritanın sağ üstündeki **⚙** düğmesi görünümü ayarlar (sunucuda saklanır):

| Görünüm | Davranış |
|---|---|
| **Tam harita** (varsayılan) | Tüm harita görünür; nokta dışarı çıkarsa eksen genişler |
| **Odaklı** | Eksenler çalışma noktası ve son izin çevresine yakınlaşır, nokta kenara gelince kayar; geçerli nokta yoksa tam harita |
| **Sabit** | Debi ve PR için alt/üst sınırları siz girersiniz; nokta dışarıda kalırsa haritada uyarı çıkar |

"İki haritaya da uygula" ile aynı ayar diğer kademeye de verilir. Ayar varsayılan dışındaysa ⚙ mavi görünür.

### Kayıt

Üst çubuktaki **● Kayıt** düğmesi her sayfadan kaydı başlatır; isim sorulmaz. Kayıt sürerken
düğmede geçen süre görünür. Düğmeye tıklayınca açılan pencerede kaydın adı değiştirilir,
boyut ve satır sayısı görülür, kayıt durdurulur.

- **Not:** Kayıt sürerken düğmenin yanındaki kutuya yazıp Enter'a basın. Not, yazmaya
  başladığınız ana iliştirilir (Enter'a bastığınız ana değil). Notlar sonradan düzeltilip silinebilir.
- **Hız:** Ayarlar → Kayıt: her çevrim, 20, 10 (varsayılan), 5, 2 veya 1 Hz. 10 Hz'de
  saatte yaklaşık 9 MB, 12 saatte yaklaşık 110 MB yer tutar.
- **Hesabı yavaşlatmaz:** Motor değerleri bir kuyruğa bırakır; biçimlendirme ve diske
  yazma ayrı bir iş parçacığında yapılır, dosya saniyede bir diske aktarılır. Disk
  yetişemezse satır atlanır ve sayısı Performans sayfasında görünür.
- **Güvenlik:** 100 MB'ı geçen kayıt `veri_002.csv`, `veri_003.csv`… diye parçalara bölünür.
  Diskte 1 GB'tan az yer kalırsa kayıt durur ve Olaylar'a yazılır. Program beklenmedik
  şekilde kapanırsa kayıt "yarım kaldı" olarak işaretlenir; o ana kadarki veri korunur.
- Bağlantı yok ya da hesap geçersizken de satır yazılır: değerler boş kalır, nedeni
  *Neden* sütununa yazılır.

Her kayıt bir klasördür (varsayılan `C:\ProgramData\VCS Monitor\kayitlar\2026-12-09_14-30-05`;
klasör Ayarlar → Kayıt'tan değiştirilebilir):

| Dosya | İçerik |
|---|---|
| `veri.csv` | Her satır bir an: zaman, süre [s], durum, ASV, girdiler, iki kademenin sonuçları, pompaj durumu ve payı, tıkanma payı, alarm seviyesi, tahmini nokta (debi, PR, yöntem), durum kodları, neden. Başlıklar Türkçe ve birimli; virgülle ayrılmış, ondalık ayırıcı nokta. Not Defteri, Excel, Python ile açılır. |
| `notlar.csv` | No, zaman, süre [s], not. |
| `bilgi.json` | Ad, başlangıç/bitiş, kayıt hızı, sürüm, bağlantı ve PLC değişken adları. |

**Kayıtlar** sayfası:

- Her kaydın adı, tarihi, süresi, boyutu ve not sayısı listelenir; üstte toplam kullanım
  ve diskteki boş yer görünür.
- **ZIP** klasörün tamamını indirir.
- **Excel**, Türkçe Excel'de doğrudan açılan bir CSV verir (`;` ayırıcı, `,` ondalık).
- Silme onay ister. "Eski kayıtları sil" önce silinecek kayıtların listesini gösterir.
- Hiçbir kayıt kendiliğinden silinmez; süren kayıt silinemez.

**İzle** kaydı aynı ekranda oynatır: Panel ve Grafikler kayıttaki değerleri gösterir, üstte
"Kayıt oynatılıyor" çubuğu çıkar.

- Zaman çizgisinin rengi hesap durumunu gösterir. Notlar çizgi üzerinde işaretlidir;
  tıklayınca o ana gidilir.
- 1×, 2×, 10× ve 60× hızda oynatılır. Boşluk tuşu oynatır/duraklatır, ← → 5 sn, Shift ile 60 sn atlar.
- Uzun kayıtlarda genel görünüm seyreltilerek yüklenir. Grafik penceresi (1/5/10 dk) her
  zaman tam ayrıntıyla gelir; "Tümü" kaydın tamamını gösterir.
- Oynatırken canlı hesap, PLC'ye yazma ve süren kayıt arka planda devam eder.
  **Canlıya dön** (Esc) ile canlı görünüme dönülür.

Ağdaki herkes kayıt başlatıp durdurabilir. Başlatan, durduran ve silen bilgisayarın IP
adresi Olaylar'a yazılır.

### Akışkan tablosu (R1233zd(E))

Buhar tablosu **0,05–29,7 barA** aralığını kapsar. Orijinal kodda aralık 0,35–12 barA idi.
Genişletilmiş tablo `tools/make_gas_table.py` ile CoolProp'tan üretilip koda
gömülmüştür. Çalışma anında CoolProp gerekmez ve hız değişmez. Orijinal 0,35–12 barA satırları
değiştirilmemiştir; bu aralıkta sonuçlar `anaKod/VCS.py` ile birebir aynıdır.
Aralık dışı bir basınç gelirse hesap durumu hangi basıncın kaç bar olduğunu yazar,
ör. "Emiş basıncı 0 barA, tablo aralığı 0,05–29,7 barA".

## Geliştirme

```bash
pip install -r requirements.txt pytest
```

```bash
python -m vcsmon run --sim --port 8990
```

```bash
python -m pytest -q tests
```

`--sim`, PLC olmadan sentetik veriyle çalışır. `tests/test_ads.py` gerçek ADS
protokolünü pyads test sunucusuyla dener (Linux).

### Klasörler

| Yol | İçerik |
|---|---|
| `anaKod/` | **Referans orijinal kod, değiştirilmez.** |
| `ornekADSkod/` | Referans ADS örneği, değiştirilmez. |
| `vcsmon/vcs_core.py` | `anaKod/VCS.py` kopyası. Farklar: isteğe bağlı `track` parametresi, genişletilmiş akışkan tablosu ve aralık dışı basınç mesajı. |
| `tools/make_gas_table.py` | Akışkan tablosunu CoolProp ile üretip `vcs_core.py`'ye gömer (yalnızca geliştirme). |
| `vcsmon/estimator.py` | Takip modlu hızlı tahminci. |
| `vcsmon/plc.py` | ADS (pyads), simülasyon ve simülasyon → PLC kaynakları. |
| `vcsmon/mapdata.py`, `vcsmon/data/` | Harita devir eğrileri, kontrol hatları ve pompaj bölgesi hesabı. |
| `vcsmon/engine.py` | Gerçek zamanlı çevrim, istatistik ve olaylar. |
| `vcsmon/alarms.py` | Pompaj/tıkanma uyarı ve alarm durum makinesi (gecikme, kalkma, olaylar). |
| `vcsmon/recorder.py` | Kayıt: CSV yazıcı, notlar, oynatma için okuma, ZIP/Excel indirme. |
| `vcsmon/web.py`, `vcsmon/static/` | Web sunucusu (yalnızca standart kütüphane) ve arayüz. |
| `vcsmon/winservice.py` | Windows servisi, kurulum sihirbazı, kaldırma. |
| `.github/workflows/release.yml` | `main` → test → exe → Windows'ta kurulum testi → Release. |

### Sürümleme

`VERSION` dosyasında ana ve ara sürüm durur (ör. `1.0`). Yama numarası, o sürümün
dayandığı commit'e kadar `main`'deki **commit sayısıdır**, örneğin `1.0.14`.
Böylece iptal edilen veya yinelenen derlemeler numarayı etkilemez; her commit sürümü
bir artırır. Aynı commit için ikinci bir derleme başlarsa sürüm zaten yayınlanmış
olduğundan atlanır. Büyük bir değişiklikte `VERSION` dosyasını `1.1` veya `2.0`
yapmak yeterlidir.

> İzleme amaçlıdır. Vana veya kompresör komutu üretmez, güvenlik kararı vermez.
