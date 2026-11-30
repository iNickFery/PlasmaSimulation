# شبیه‌سازی آب فعال‌شده با پلاسمای لغزان (Gliding Arc) و باکتری‌کشی E. coli (Rust)

شبیه‌سازی سینتیک شیمیایی pH، گونه‌ی ONOOH و مرگ E. coli در ۱۰۰ میلی‌لیتر آب مقطر که با پلاسمای لغزان در هوا و از فاصله‌ی ۲ سانتی‌متر تابش می‌گیرد. بازه‌ی شبیه‌سازی ۰ تا ۱۲۰ ثانیه است.

## هشدار مهم درباره‌ی اعتبار مدل

این مدل **نیمه‌پدیده‌شناختی** است و نباید به‌عنوان پیش‌بینی فیزیکی خالص خوانده شود.

- ثابت‌های شیمی فاز مایع (`k1`، `k_iso`، `ka_o`) و شارهای تولید (`q_h`، `q_n`، `q_p`) از مقاله‌ها گرفته شده‌اند (منبع هر عدد در `params.txt` آمده است).
- رفتار «خاموش تا ثانیه‌ی ۳۰، روشن تا ۹۰، دوباره خاموش» از ادبیات استخراج نمی‌شود. این الگو مشاهده‌ی آزمایشگاهی است و در مدل به‌صورت پنجره‌ی زمانی روی تشکیل ONOOH (`t_on`، `t_off`) اعمال شده است.
- پارامترهای `kc`، `n_hill` و `k_kill` برازش نشده‌اند و فقط طوری انتخاب شده‌اند که زمان‌های بحرانی را بازتولید کنند. برای نتیجه‌ی معتبر باید با داده‌ی تجربی کالیبره شوند.
- با ثابت‌های ادبیات، غلظت ONOOH در این مدل فقط در حد 10⁻⁵ µM است. بعضی مقاله‌ها می‌گویند ONOOH به‌تنهایی برای کشتن کافی نیست و گونه‌های دیگر (مثل O₂NOOH) نقش دارند.
- در این مدل نرخ کشتار بعد از شروع به یک فلات می‌رسد و در ثانیه‌ی ۹۰ سقوط می‌کند. «قله‌ی دقیق در ۶۰ ثانیه» بازتولید نمی‌شود.

## اجرا روی GitHub

| گردش‌کار | چه زمانی | کار |
|---|---|---|
| **CI** | خودکار با هر push | ساخت، آزمون‌های واحد، اجرای کوتاه بدون ویدیو (CSV و PNG) |
| **Simulation** | دستی | اجرای کامل: CSV، نمودارها، `simulation.gif` و `simulation.mp4` (1080p) |

اجرای دستی: برگه‌ی **Actions** ← **Simulation** ← **Run workflow**. پس از پایان، خروجی‌ها در بخش **Artifacts** همان اجرا هستند و خلاصه‌ی نتایج در صفحه‌ی اجرا نمایش داده می‌شود.

با GitHub CLI:

```bash
gh workflow run simulation.yml -f speed=1 -f gif_speed=4 -f fps=30
gh run watch
gh run download
```

سیستم اجرا `ubuntu-26.04` و نسخه‌ی Rust برابر `1.100.0` (فایل `rust-toolchain.toml`) است. نسخه‌ی کتابخانه‌ها با `Cargo.lock` و `--locked` ثابت است.

## اجرا روی کامپیوتر خودتان

```bash
# نصب Rust از https://rustup.rs (نسخه‌ی لازم از rust-toolchain.toml خوانده می‌شود)
sudo apt install ffmpeg              # فقط برای MP4

cargo test --release
cargo run --release                  # همه‌ی خروجی‌ها در پوشه‌ی results/
cargo run --release -- --no-video    # فقط CSV و PNG
cargo run --release -- --speed 1 --gif-speed 4 --fps 60
cargo run --release -- --params my_params.txt --out results_2
```

گزینه‌ها: `--params`، `--out`، `--speed` (سرعت MP4، پیش‌فرض ۱ یعنی زمان واقعی و ویدیوی ۱۲۰ ثانیه‌ای)، `--gif-speed` (پیش‌فرض ۴ تا حجم GIF کم بماند)، `--fps`، `--no-video`، `--no-gif`، `--no-mp4`. فایل `.cargo/config.toml` روی پردازنده‌های Intel/AMD دستورالعمل `x86-64-v3` (AVX2) را انتخاب می‌کند. روی پردازنده‌ی قدیمی‌تر یا ARM آن را حذف کنید.

## خروجی‌ها (پوشه‌ی results/)

| فایل | محتوا |
|---|---|
| `result.csv` | pH، [H⁺]، نیتریت، H₂O₂، ONOOH، کسر زنده و مرده، نرخ کشتار، کاهش log10 بر حسب زمان (گام ۰٫۰۵ ثانیه) |
| `ph.png`، `onooh.png`، `kill_rate.png`، `live_fraction.png` | نمودارهای ثابت با خط‌های قرمز در ۳۰، ۶۰ و ۹۰ ثانیه |
| `simulation.gif` | انیمیشن ۹۶۰×۵۴۰، ۱۵ فریم بر ثانیه، تکرار بی‌پایان، سرعت ۴ برابر (حدود ۲۰ مگابایت) |
| `simulation.mp4` | ویدیوی ۱۹۲۰×۱۰۸۰ با سرعت واقعی (۱x)، ۱۲۰ ثانیه، نرخ فریم قابل‌تنظیم (پیش‌فرض ۳۰) |
| `summary.txt` | زمان شروع، قله و پایان نرخ کشتار، حداکثر ONOOH، کاهش لگاریتمی |

هر فریم ویدیو سه نمودار هم‌گام با زمان، و نمای شماتیک کوره‌ی پلاسما، آب ۱۰۰ mL، ذرات ONOOH (بنفش) و E. coli زنده (سبز) و مرده (قرمز) را نشان می‌دهد.

## مدل ریاضی

متغیرها (µM): h = [H⁺]، N = نیتریت کل، P = H₂O₂، O = ONOOH، S = کسر E. coli زنده.

```
pH = 6 - log10(h)
r1   = k1 h N P G(t)            NO2- + H2O2 + H+ -> ONOOH
riso = k_iso fO O               ONOOH -> NO3- + H+
rdis = k_dis (fN N)^2           2 HNO2 -> NO + NO2 + H2O
G(t) = sigma((t - 30)/w) sigma((90 - t)/w)

dh/dt = q_h - r1 + riso
dN/dt = q_n - r1 - 2 rdis
dP/dt = q_p (1 + amp exp(-((t - t_pk)/tau)^2)) - r1 - k_p P
dO/dt = r1 - riso
dS/dt = -k_kill  O^n/(O^n + kc^n)  S
```

حل‌گر: Rosenbrock23 (مرتبه‌ی ۳ با تخمین خطای مرتبه‌ی ۲، L-پایدار) با گام تطبیقی، `rtol = 1e-8` و `atol = 1e-14`، ژاکوبین عددی. دقت `f64` برای این سیستم کافی است، چون عدم‌قطعیت پارامترها بسیار بزرگ‌تر از خطای عددی است.

## منابع پارامترها

- Lukes و همکاران، *Plasma Sources Sci. Technol.* 23, 015019 (2014): ثابت `k1`.
- Molina، Kissner و Koppenol، *Dalton Trans.* (2013): `k_iso`.
- Koppenol و همکاران، *Chem. Res. Toxicol.* 5, 834 (1992): pKa و `k_iso`.
- مطالعه‌ی gliding arc و E. coli (ScienceDirect، «Use of plasma gliding arc discharges on the inactivation of E. Coli in water»): `q_p` و `q_h`.

## مجوز قلم

قلم DejaVu Sans در `assets/` با مجوز خودش (`DejaVu-LICENSE.txt`) همراه است.
