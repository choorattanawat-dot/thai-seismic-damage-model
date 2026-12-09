# แบบจำลองความเสียหายของอาคารจากแผ่นดินไหวในระดับมหภาค (ประเทศไทย)

โค้ดวิทยานิพนธ์ ใช้เฉพาะเครื่องมือโอเพนซอร์ส/ฟรี (OpenSeesPy, OpenQuake)

## โครงสร้างโฟลเดอร์
- `opensees/` : โมเดล OpenSeesPy อาคาร RC 3 ชั้น (pushover) และแอป Streamlit (`app.py`, รันด้วย `run_app.bat`) ดูรายละเอียดใน `README_TH.md`
  - `biaxial/` : เปรียบเทียบเสา 3 มิติ (biaxial)
- `mdof/` : โมเดลอาคารหลายชั้นแบบ shear (MDOF) และแอป (`mdof_app.py`, `run_mdof.bat`)
- `shophouse/` : โมเดลและตรวจสอบชิ้นส่วนอาคารตึกแถว

## การใช้งานเบื้องต้น
Python 3.12 + venv แล้วติดตั้ง `openseespy streamlit numpy matplotlib pandas`
