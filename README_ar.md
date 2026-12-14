# e2m2e: Earth to Moon, Moon to Earth

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="assets/banner-dark.png">
    <img src="assets/banner.png" alt="e2m2e: Earth to Moon, Moon to Earth" width="100%">
  </picture>
</p>

[English](README_en.md) | [简体中文](README.md) | [繁體中文](README_zh-TW.md) | [日本語](README_ja.md) | [한국어](README_ko.md) | [Русский](README_ru.md) | [Français](README_fr.md) | [Deutsch](README_de.md) | [Español](README_es.md) | [Português](README_pt.md) | [العربية](README_ar.md)

[![License](https://img.shields.io/badge/License-Apache%202.0-blue.svg)](LICENSE)
[![Python Version](https://img.shields.io/badge/python-3.10%2B-blue)](https://www.python.org/)
[![CI](https://github.com/ouyangjiahong26/e2m2e/actions/workflows/ci.yml/badge.svg)](https://github.com/ouyangjiahong26/e2m2e/actions/workflows/ci.yml)
[![Rust: 1.98.0](https://img.shields.io/badge/rust-1.98.0-orange.svg)](https://www.rust-lang.org/)
[![cislunarspace.cn](https://img.shields.io/badge/cislunarspace.cn-%D8%A7%D9%84%D8%AF%D9%84%D9%8A%D9%84-16213e)](https://cislunarspace.cn)

e2m2e مجموعة أدوات خوارزمية للفضاء السيزلوني، أي الفضاء بين الأرض والقمر. تغطي مدارات المهمات وعائلات المدارات في مسألة الأجسام الثلاثة المقيدة الدائرية CR3BP، والانتشار باستخدام الإيفيميريس، وتصميم التحويلات المدارية، والحفاظ على المدار، وتحويلات الإحداثيات الزمكانية، وكتالوج المدارات، وتحليل مناطق الفضاء السيزلوني. تتولى المسارات الحسابية الكثيفة إضافة Rust المسماة `e2m2e._integrators` والمبنية بـ PyO3، بينما يتولى جانب Python بناء المسائل وتنظيم الخوارزميات وتحديد حدود الواجهة.

يمكن للمستدعي العمل داخل العملية عبر `from e2m2e.api import Facade`، أو استخدام سطر الأوامر عبر `e2m2e <اسم الأداة>`، أو الوصول إلى المجموعة نفسها من عميل MCP عبر `e2m2e mcp-serve`. وتتصل الواجهة الرسومية عبر بروتوكول sidecar الخاص بـ `e2m2e serve-stdio`. تشترك مسارات الاستدعاء الأربعة في قائمة أدوات واحدة. تأتي أسماء الأدوات ونماذج المعاملات من `tool_inventory(Facade())`، ويُشتق مخطط MCP ومعاملات سطر الأوامر من نماذج الطلب نفسها. إعداد كل مسار استدعاء في [كيفية الاستدعاء](#كيفية-الاستدعاء).

للحصول على الخلفية قبل البدء، راجع قاعدة المعرفة الصينية [دليل الفضاء السيزلوني](https://cislunarspace.cn) التي يصونها المؤلف نفسه. تبدأ من نطاق الفضاء وخصائص بيئته، ثم تنتقل إلى عائلات المدارات وتصميم التحويلات، وتضم [معجما للمصطلحات](https://cislunarspace.cn/glossary/) بالصينية والإنجليزية.

## التثبيت

تُنشر حزم wheel على PyPI العام، ولا يُنشر سوى wheel دون sdist:

```bash
uv pip install e2m2e
```

المنصات المدعومة هي linux x86_64 و windows x86_64، وتشترط حزم Linux إصدار glibc 2.35 أو أحدث. عملية الإصدار ومصفوفة المنصات في [docs/release.rst](docs/release.rst).

التطوير من الشيفرة المصدرية:

```bash
git clone https://github.com/ouyangjiahong26/e2m2e.git
cd e2m2e
make dev
```

يزامن `make dev` اعتماديات Python، وينزّل CSPICE ونوى الإيفيميريس، ويبني إضافة Rust بواسطة maturin.

<details>
  <summary>تثبيت make في Windows</summary>
  لا يوفر Windows الأمر `make` افتراضيا. ثبته بواسطة [Scoop](https://scoop.sh/) في PowerShell:

  ```powershell
  Set-ExecutionPolicy RemoteSigned -Scope CurrentUser
  irm get.scoop.sh | iex
  scoop install make
  ```
</details>

لا تُوزع نوى الإيفيميريس SPICE مع الحزمة. توجد النوى الافتراضية في حزمة `kernels/v2` لدى [cislunarspace/e2m2e-assets](https://jihulab.com/cislunarspace/e2m2e-assets) ويمكن تنزيلها دون حساب. تبقى الأصول مستضافة على Jihulab، ونقل مستودع الشيفرة إلى GitHub لا يغير عنوان الأصول. ينزلها `make dev` إلى `kernels/`. بعد تثبيت إصدار منشور، نزّل ملفات النوى المطلوبة من ذلك السجل إلى أي دليل واجعل `SPICE_KERNEL_DIR` يشير إليه. لا تحتاج توليد العائلات وتحليل المناطق في CR3BP الخالص إلى نوى، بينما يحتاج التصميم والانتشار وتحويلات الإحداثيات المعتمدة على الإيفيميريس إليها.

## البدء السريع

نصمم مدار Halo حول النقطة L2 في الفضاء السيزلوني. السعة 30000 km والانتشار 7 أيام:

```python
from e2m2e.api import Facade

facade = Facade()

result = facade.design_orbit(
    orbit_type="halo",
    collinear_point=2,
    amplitude=30000.0,
    epoch=[2024, 1, 1, 0, 0, 0.0],
    duration=7.0 * 86400.0,
)

print(result.status, result.orbit_type)
print(result.initial_state)
```

يعيد `design_orbit` كائنا من النوع `DesignOrbitResponse`. `status` هو حالة التقارب، و`initial_state` هو الحالة القصورية في إطار GCRS عند الحقبة بوحدتي km و km/s، مأخوذة عند العقدة الأولى بعد تصحيح الإيفيميريس. أما `states` و `times` فتحتويان المدار المرجعي غير البعدي في الإطار الاقتراني. ويحتوي `ephemeris` بيانات الإيفيميريس الاسمية مع موضع وسرعة GCRS وحقول الإطار الاقتراني. زد `duration` لقوس أطول. يحتاج هذا المثال نوى SPICE، وطريقة الحصول عليها في قسم التثبيت.

## نطاق الأدوات

يقدم e2m2e مجموعة أدوات واحدة موزعة بحسب المسؤولية على ثلاث فئات: مدخل مستوى المهمة `Facade`، وكتالوج المدارات `Catalog`، وتحليل المناطق `Spatiography`. تشترك واجهة العملية وسطر الأوامر و MCP و sidecar الرسومي في هذه المجموعة. تصف الأقسام التالية كل فئة، والقائمة الكاملة ومعاملاتها تأتي من `tool_inventory(Facade())`.

### أدوات مستوى المهمة (Facade)

- `design_orbit`: تصميم مدارات المهمة. يغطي `orbit_type` القيم `dro` و`direct_prograde_orbit` و`low_lunar_orbit` و`nrho` و`halo` و`lyapunov` و`lissajous` و`axial` و`vertical` و`resonant_orbit` و`elliptical_lunar_frozen_orbit`، ونقطتي المكوث المثلثيتين L4 و L5 بالنوعين `l4` و`l5` وتفرعاتهما `short_period_orbit` و`long_period_orbit` و`horseshoe`، إضافة إلى الأنواع الثلاثة القريبة من الأرض `low_earth_orbit` و`medium_earth_orbit` و`highly_elliptical_orbit`. تشمل السلسلة التصحيح التفاضلي والرمي المتعدد والاستمرار، من التقدير الأولي في CR3BP عبر تصحيح الإيفيميريس إلى انتشار عالي الدقة. النوعان `l4` و`l5` مدارات ليساجو ثلاثية التردد، وتُقسم سعة الحركة داخل المستوى بين نمط قصير الدور ونمط طويل الدور وفق اتفاق التوزيع المتساوي؛ وغلاف السعة داخل المستوى (0, 100000] km للنوع `l4` و(0, 95000] km للنوع `l5`. يوجد مثال في `examples/main_triangular_lissajous.py`.
- `control_orbit`: محاكاة مونت كارلو للحفاظ على المدار. تدعم ثلاثة قوانين تحكم هي نقطة السمة والنقطة الهدف الصارمة والنقطة الهدف المرنة، إضافة إلى محاكاة أخطاء تحديد المدار والدفع وإدارة الزخم الزاوي بالتحكم المشترك بدافعات التوجيه. يمكن أن يأتي المدار الاسمي من سجل في الكتالوج أو من كائن إيفيميريس، ولا تشترط الواجهة سوى جدول حالات متساوية التباعد مثل `NominalOrbit`. الحساب المسبق لمجموعة الحلول الأساسية لأنماط Floquet وعوامل الإسقاط خارج نطاق هذا المستودع، والسبب في [.out-of-scope/nominal-orbit-floquet-precompute.md](.out-of-scope/nominal-orbit-floquet-precompute.md).
- `transfer_design`: تصميم التحويلات المدارية بطرق دفعية ومنخفضة الطاقة ومنخفضة الدفع وبحث شبكي. تشمل الطرق الدفعية حل لامبيرت مع مسح porkchop، وتحسين متعدد الدفعات بمتجه لودن الأساسي، وتحويل هوهمان المباشر. وتشمل الطرق منخفضة الطاقة مساعدة الجاذبية القمرية، والالتقاط الباليستي عند حدود الاستقرار الضعيف، ووصل المتعددات الثابتة ومقاطع بوانكاريه. أما الطرق منخفضة الدفع فتستخدم تقديرا أوليا بقانون Q مع الرمي أو التجميع. وتعمل طريقة البحث الشبكي المتبوعة بالبرمجة غير الخطية على جانب Rust بالتوازي عبر Rayon.
- `mission_architecture_search`: بحث شبكي في سلاسل المساعدة الجاذبية المتعددة بين الكواكب (MGA). يُحل كل مقطع بلامبيرت، وتُرشح نقاط المساعدة بشرط تساوي المعامل في التحليق غير المدفوع وبقيود الحضيض، ثم تُقيّم المرشحات بمعامل تيسران الشمسي، وتُعاد أول N نتيجة.
- `low_thrust_preliminary`: التصميم الأولي للتحويلات منخفضة الدفع. تبني طريقة Sims-Flanagan المباشرة ذات الدفعات الوسيطة المقطعة المسألة غير الخطية، ويحلها SLSQP ويعطي مصفوفة يعقوبية تحليلية كاملة. يوفر المحرك مستوى مخروطي لجسمين ومستوى n جسما بالإيفيميريس.
- `orbit_propagation`: انتشار المدارات. يدعم نواة التكامل في Rust انتشار مصفوفة انتقال الحالة وكشف الأحداث النهائية.
- `spacetime_transform`: تحويلات الإحداثيات الزمكانية. تدعم J2000 و ITRF93 بدقة SPICE و IAU 2006 و ITRF أصليا متوافقا مع GMAT والمحورين الديناميكيين VNB و LVLH. وتدعم أيضا التحويلات الزمكانية المقترنة TDT+GCRS و TDB+EBCRS على محرك r2s2 مع الحدود النسبية.
- `valid_ranges`: نطاقات المعاملات المسموحة والخيارات المتقطعة لـ `design_orbit` وتوليد العائلات في كل شرط. تُثبت مجموعات القيم حسب إصدار الحزمة.

### كتالوج المدارات (Catalog)

يعتمد الكتالوج على `records/*.json + *.npz` مصدرا للحقيقة، و`catalog.db` مجرد فهرس قابل لإعادة البناء.

- `orbit_family_generation`: توليد عائلات المدارات ويغطي `halo` و`nrho` و`axial` و`lyapunov` و`vertical` و`lissajous` و`short_period_orbit` و`long_period_orbit` و`horseshoe` و`dro` و`direct_prograde_orbit` و`low_lunar_orbit` و`resonant_orbit` والعائلتين المضاعفتين للدور `figure_eight` و`ring`. يثبت النوع `lissajous` على L4 و L5 السعة خارج المستوى ويمسح السعة داخل المستوى ضمن غلاف (0, 40000] km. عند تفعيل الكتالوج تُدخل العناصر واحدا تلو الآخر ويمكن استرجاع العائلة كاملة عبر `family_id`. بيانات الأساس المرافقة للمستودع هي `baseline-lissajous-l4` و`baseline-lissajous-l5`، ويوصف غلاف سعة التوليد واستيراد بيانات الأساس في القسم الفرعي L4/L5 من صفحة المسار الكامل لمدارات المهمة في موقع التوثيق.
- `catalog_query`: استعلام متعدد الأبعاد مع تصفية يعيد قائمة ملخصات.
- `catalog_get`: سجل كامل حسب `record_id` مع مقاطع المصفوفات ولقطة الطلب.
- `catalog_tag`: كتابة وسوم تعليمية مع استبدال الوسوم السابقة بالكامل.
- `catalog_export`: تجميع مجموعة جزئية من الاستعلام وتصديرها، ويمكن فتح الحزمة المصدّرة ككتالوج مباشرة.
- `catalog_terminology`: مفتاح وسوم التصنيف والمجموعتين المغلقتين لقيم `orbit_family` و`transfer_type`، دون معاملات.
- `catalog_delete`: حذف سجل حسب `record_id`، ولا يمكن التراجع.
- `catalog_sweep`: مسح دفعي لفضاء المعاملات إلى الكتالوج، مع نافذة طاقة جاكوبي وشبكات للسعة وارتفاع الحضيض. لا تملك العائلة القمرية المركز `direct_prograde_orbit` بعدا لنقطة المكوث.

### تحليل المناطق (Spatiography)

- `spatiography_scales`: حساب تحليلي لمقاييس المناطق.
- `spatiography_classify`: تصنيف في خمس مناطق.
- `spatiography_interval_classify`: تصنيف بفترات في خمس مناطق مع عدم يقين، ويعيد وسم المنطقة الممكنة ووسم المنطقة المؤكدة.
- `spatiography_boundaries`: هندسة حدود المناطق.
- `spatiography_resonance_atlas`: أطلس الرنين.
- `spatiography_dynamical_map`: خريطة المصير بستة نطاقات ومستويين.

### النوى العددية و SPICE

تشارك هذه الطبقة جميع الأدوات.

- نوى التكامل في Rust: رونغ-كوتا بخطوة واحدة (PD45 و PD78 و RK89) وآدامز متعدد الخطوات ومكامل شتورمر-كاول من الرتبة الثانية. يدعم انتشار مصفوفة انتقال الحالة وكشف الأحداث، وتشمل دلالة الحدث terminal و direction.
- نماذج الديناميكا: CR3BP للتصميم السريع، ومسألة n جسما بالإيفيميريس على SPICE للاستقراء الدقيق، و BCR4BP باضطراب شمسي تحليلي، والتحويل بين النماذج الثلاثة.
- نماذج القوى عالية الدقة: جاذبية الكتل النقطية والأجسام الثالثة، ومجال جاذبية بالتوافقيات الكروية مع المد الصلب، وضغط الإشعاع الشمسي بمعاملات ECOM التسعة، ومقاومة الغلاف الجوي، وضغط الإشعاع الشمسي، والدفع المستمر.
- الإيفيميريس وإدارة الزمن في SPICE: تحميل النوى، ومقاييس الزمن UTC و TDB و TAI، واستعلامات حالات الأجسام ودوران الأطر.

## كيفية الاستدعاء

الاستدعاء داخل العملية موضح في البدء السريع. في سطر الأوامر يقابل كل أداة أمرا فرعيا، وتتحول الشرطات السفلية في اسم الأداة إلى شرطات، مثل `e2m2e design-orbit --help`.

يحتاج MCP إلى اعتمادية اختيارية:

```bash
uv pip install "e2m2e[mcp]"
```

سجل الخادم في إعداد `mcpServers` لدى عميل MCP كما في المثال التالي. يشير `command` إلى الملف التنفيذي `e2m2e` في البيئة التي ثُبت فيها e2m2e. وعندما يشير `cwd` إلى جذر المستودع يجد الخادم نوى الإيفيميريس في `kernels/`. وإذا كانت النوى في موضع آخر فاضبط `SPICE_KERNEL_DIR` في `env`.

```json
{
  "mcpServers": {
    "e2m2e": {
      "command": "/path/to/venv/bin/e2m2e",
      "args": ["mcp-serve"],
      "cwd": "/path/to/e2m2e"
    }
  }
}
```

بعد الإعداد يمكن بدء المهام بلغة طبيعية من العميل، مثل:

> صمم مدار NRHO جنوبيا حول L2 بارتفاع حضيض 3000 km.

## التوثيق

التوثيق منظم حسب المهمة وينتقل صفحة بصفحة من التثبيت والمدار الأول إلى التصميم والانتشار والحفاظ والتحويلات والكتالوج والمناطق والإحداثيات واستكشاف الأخطاء. وتولد طبقة المرجع الأداة `scripts/gen_docs.py` من docstring الشيفرة وأوصاف الحقول. الموقع غير منشور حاليا، فابنِه محليا واعرضه في `public/`:

```bash
make docs
```

يبني `make docs` باعتماديات Node المثبتة في `docs/package-lock.json` ويكتب ملفات الموقع في `public/`. لا يحتاج بناء التوثيق إلى تثبيت المشروع ولا Rust ولا SPICE، ويشغل `docs-check` في CI الأوامر نفسها مع كل PR.

قرارات التصميم في [docs/adr/](docs/adr/). وهي مكتوبة بالصينية من ADR 0043 فصاعدا، أما المدخلات الأقدم فأرشيف تاريخي بالإنجليزية. الأوصاف المرجعية لحقول الواجهة هي أوصاف الحقول في نموذجي الطلب والاستجابة، ويأتي `--help` في سطر الأوامر ومخطط MCP من المصدر نفسه.

### مواقع ذات صلة

<a href="https://cislunarspace.cn"><picture><source media="(prefers-color-scheme: dark)" srcset="assets/cislunarspace-dark.png"><img src="assets/cislunarspace.png" alt="cislunarspace.cn" width="120"></picture></a>

يجمع [دليل الفضاء السيزلوني](https://cislunarspace.cn) مفاهيم الفضاء السيزلوني وعائلات مداراته والممارسة الهندسية فيه، ويرتب مدخلاته بالصينية والإنجليزية.

## جولة في المستودع

يتابع هذا القسم استدعاء `design_orbit` واحدا عبر الوحدات التي يمر بها، لمساعدة القارئ على تحديد الملفات أثناء قراءة الشيفرة. مسؤوليات الطبقات واتجاهات الاعتماد في قسم Architecture & Data Flow من [AGENTS.md](AGENTS.md).

يقع `Facade.design_orbit` في `e2m2e/api/facade.py`. يتحقق أولا من المعاملات ويكمل القيم الافتراضية بنموذج الطلب في `e2m2e/api/models/design.py`، ثم يدخل `e2m2e/algorithm/design/design_orbit.py` ويتفرع حسب `orbit_type`. وبأخذ عائلة CR3BP مثالا، تختار `e2m2e/algorithm/family/orbits` العائلة وتعطي التقدير الأولي، وتبني `e2m2e/algorithm/dynamics` ديناميكا الإطار الاقتراني ونقاط المكوث، وتدير `e2m2e/algorithm/coordinate/synodic_j2000.py` عقد الرمي إلى J2000، وتجمع `e2m2e/algorithm/forces` نموذج القوى حسب مفاتيح الاضطراب. تستخدم العائلات غير المستقرة مثل Halo و NRHO الرمي المقطع، وتستخدم المدارات المستقرة مثل DRO الرمي المتعدد، ويطبع نموذج الطلب طريقة التصحيح لكل عائلة.

تدخل عمليات الرمي والتكامل إضافة Rust عبر `e2m2e/integrators.py`، والتطبيق في `crates/e2m2e-integrators`، ونماذج القوى ومصفوفات انتقال الحالة في `crates/e2m2e-forces`. تأتي الثوابت من `e2m2e/data/constants/constants.toml`، والإيفيميريس من نوى SPICE التي تحملها `e2m2e/data/kernels`، وتستخدم أثناء الرمي جداول عينات محسوبة مسبقا. تعود النتائج إلى طبقة الواجهة وتجمع في `DesignOrbitResponse`. وعند تفعيل الكتالوج تبني `build_design_record` في `e2m2e/api/catalog_ingest.py` السجل، ويدخله `Facade.design_orbit` عبر `Catalog.auto_ingest`، ويُكتب السجل في الدليل الذي يحدده `catalog_dir` (`Config` أو `E2M2E_CATALOG_DIR`)؛ وإذا لم يكن محددا يبلغ الاستدعاء `CATALOG_NOT_CONFIGURED`.

## التطوير والتحقق

تُبنى بيئة التطوير بالأمر `make dev`. وللاستكشاف التفاعلي أو قياسات الأداء استخدم `make dev-release`.

```bash
make test    # مساحة عمل Rust وجميع اختبارات Python
make check   # التنسيق والتحليل الساكن والأنواع وبوابات البنية
```

## المساهمة

راجع [CONTRIBUTING.md](CONTRIBUTING.md). فقوالب issue و PR والوسوم ومسار الحالات وقواعد كتابة النص كلها هناك.

## الاقتباس

إذا أفاد e2m2e بحثك فاقتبسه كما يلي:

```bibtex
@software{e2m2e,
  title = {e2m2e: Earth to Moon, Moon to Earth Transfer Orbit Design Library},
  author = {ouyangjiahong},
  email = {ouyangjiahong22@nudt.edu.cn},
  url = {https://github.com/ouyangjiahong26/e2m2e},
  version = {5.13.0},
  year = {2026},
}
```

## الترخيص

Apache License 2.0، والشروط في [LICENSE](LICENSE). الاستثناء هو `crates/e2m2e-levelset`، فهو مشتق من ToolboxLS ومرخص بترخيص ACM غير التجاري، وتخضع حزم wheel التي تحتوي خرجه المترجم للشروط نفسها. تخضع مكونات الطرف الثالث لتراخيصها، والبيان في [NOTICE](NOTICE). أما الإصدارات من 3.1.11 إلى 5.9.11 المنشورة قبل 2026-11-04 فتبقى على ترخيص Apache 2.0 الذي نشرت به.
