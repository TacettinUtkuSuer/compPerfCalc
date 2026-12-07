"""Sürüm numarasını üretir ve exe'ye gömülecek dosyaları yazar.

Kullanım: python tools/make_version.py <build_no>
  * VERSION dosyasındaki ana.ara sürüme build numarası eklenir (ör. 1.0 + 7 → 1.0.7).
    CI'da build numarası main'deki commit sayısıdır (git rev-list --count HEAD).
  * vcsmon/_version.py güncellenir (web arayüzünde görünen sürüm)
  * build/version_info.txt üretilir (Windows dosya özelliklerindeki sürüm)
Çıktı: sürüm numarası (stdout).
"""
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def main():
    base = (ROOT / "VERSION").read_text(encoding="utf-8").strip()
    build = int(sys.argv[1]) if len(sys.argv) > 1 else 0
    ver = f"{base}.{build}"
    parts = [int(p) for p in ver.split(".")] + [0] * 4
    (ROOT / "vcsmon" / "_version.py").write_text(f'__version__ = "{ver}"\n', encoding="utf-8")
    t = tuple(parts[:4])
    info = f"""VSVersionInfo(
  ffi=FixedFileInfo(filevers={t}, prodvers={t}, mask=0x3f, flags=0x0, OS=0x40004, fileType=0x1, subtype=0x0, date=(0, 0)),
  kids=[
    StringFileInfo([StringTable('041f04b0', [
      StringStruct('CompanyName', 'compPerfCalc'),
      StringStruct('FileDescription', 'VCS Monitor - Beckhoff ADS kompresör harita hesabı'),
      StringStruct('FileVersion', '{ver}'),
      StringStruct('InternalName', 'VCSMonitor'),
      StringStruct('OriginalFilename', 'VCSMonitor-v{ver}.exe'),
      StringStruct('ProductName', 'VCS Monitor'),
      StringStruct('ProductVersion', '{ver}')])]),
    VarFileInfo([VarStruct('Translation', [0x041f, 1200])])
  ]
)
"""
    (ROOT / "build").mkdir(exist_ok=True)
    (ROOT / "build" / "version_info.txt").write_text(info, encoding="utf-8")
    print(ver)


if __name__ == "__main__":
    main()
