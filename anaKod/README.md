VCS   |   R1233zd(E)   |   İki kademeli kompresör

1. TEK DOSYAYLA ÇALIŞTIRMA

Python 3.10 veya daha yeni bir sürüm önerilir. VCS.py tek başına çalışır.
Haritalar, özellik tabloları ve hesaplama fonksiyonları dosyaya gömülüdür.
CoolProp, pip paketi veya TwinCAT kurulumu gerekmez.

Bu klasörde CMD aç. Windows'ta python komutu tanınmıyorsa kurulu Python
başlatıcısı için py -3 kullanabilirsin.

    python VCS.py
    python VCS.py 1 20 2 4 71.48 32000 0
    python VCS.py 1 20 2 4 71.48 32000 0 --all

İlk komut varsayılan sentetik örneği çalıştırır. Varsayılan girdileri değiştirmek
için VCS.py başındaki ORNEK satırını düzenleyebilirsin. İkinci komutta değerleri
doğrudan verirsin. Üçüncü komut ayrıntılı tanı sonuçlarını da gösterir.

2. GİRİŞLERİN SIRASI

1   P_suc_barA       Statik emiş basıncı, mutlak bar
2   T_suc_C          Statik emiş sıcaklığı, °C
3   P_cross_barA     Yatak beslemesi ayrıldıktan sonraki statik ara basınç, mutlak bar
4   P_dis_barA       Statik basma basıncı, mutlak bar
5   T_dis_C          Statik basma sıcaklığı, °C
6   RPM              Gerçek mil hızı, rpm
7   ASV              Kapalı teyitli 0, açık veya teyitsiz 1

Emiş sensörleri her iki dönüş bağlantısının önündedir. Hız ve debi düzeltmesi
programda yapılır. Ölçülen değerleri girişte ayrıca düzeltme.

3. ANA ÇIKIŞLAR VE ÖRNEK SONUÇ

Alan                     Birim     Yukarıdaki örnekte
Mdot_Corr_1              kg/s      0.40348450
Mdot_Real_1              kg/s      0.39560511
PR_TT_1                  -         1.98734342
Mdot_Corr_2              kg/s      0.19476064
Mdot_Real_2              kg/s      0.36659845
PR_TT_2                  -         2.00823998

Mdot_Real alanları tahmindir. Harita eksenleri Mdot_Corr ve PR_TT.
Devir, verim, sıcaklık ve yatak debisi yardımcı çıkışlardır.
Show_Point=False ise noktayı çizme. Current=False ise yeni hesap yoktur.
Calculation_Valid=False ise Status ve Reason alanlarını kontrol et.
ASV açıkken sonuç yalnızca eğilim takibi içindir.

4. ÇEVRİM VE PYTHON İÇİ KULLANIM

100 sentetik çevrim, yaklaşık 10 saniye
    python VCS.py --bench 100

Harici bir sürecin güncellediği JSON dosyasından ölçüm okuma
    python VCS.py --cycle sensors.json display.json --period-ms 100

Çıktı için ayrı bir dosya seç. display.json her çevrim yenilenir. Ctrl+C ile durdur.
Her yeni ölçümde kaynağın verdiği gerçek zaman damgasını kullan. Aşağıdaki
sample_unix_ms yalnızca formatı gösterir. Sabit bırakılırsa paket eskimiş sayılır.

{"sample_unix_ms":1700000000000,"P_suc_barA":1.0,"T_suc_C":20.0,"P_cross_barA":2.0,"P_dis_barA":4.0,"T_dis_C":71.48,"RPM":32000,"ASV":0}

Yedi girişi doğrudan başka bir Python programından kullanma

    from VCS import Estimator, Sample, MAIN
    model = Estimator()
    x = Sample(1, 20, 2, 4, 71.48, 32000, 0)
    sonuc = model.update(x)
    print({k: sonuc[k] for k in MAIN})
    print(sonuc["Status"], sonuc["Current"], sonuc["Calculation_Valid"])

Ardışık ölçümlerde model nesnesini sakla. Her yeni ölçümde model.update(x)
çağrısını tekrarla. Tek nokta modunda çözüm süresi kısıtlanmaz. JSON çevriminde
100 ms periyot için 70 ms yazılımsal süre bütçesi kullanılır. Bu süre garanti edilmez.

5. TWINCAT KLASÖRÜ

Python v1.7 bağımsızdır. TwinCAT klasöründe v1.7.1 PLC kaynakları ve HTML
kurulum kılavuzu vardır. PLC tarafını elle kurmak istersen kılavuzu aç.
Python ASV=0 ile PLC inASVClosed=TRUE aynı durumu ifade eder.
Python ve PLC otomatik bağlı değildir. ADS ve gerçek sensör eşlemesi yoktur.
İki uygulama da yalnızca izleme içindir. Vana veya kompresör komutu üretmez.
PLC kaynakları hedefte derlenmemiş ve CX2062 üzerinde zamanlanmamıştır.

EK NOT

Bu kodu çalıştırmak istiyorum. Sonrasında değişiklikler yapılacak ama hiçbir zaman bu klasörde değişiklik yapma referans olarak orjinal hep kalsın.
