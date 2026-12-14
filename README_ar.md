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

e2m2e مجموعة أدوات خوارزمية للفضاء السيزلوني. تجمع تنظيم المهام في Python والحساب العددي في Rust وبيانات الإيفيميريس من SPICE في واجهة واحدة، لتصميم المدارات والانتشار والتحويلات المدارية والحفاظ على المدار وتحويلات الإحداثيات وكتالوج المدارات وتحليل مناطق الفضاء السيزلوني.

المدخل الرئيسي هو `Facade`. تتوافر الأدوات نفسها عبر سطر الأوامر وMCP وsidecar للواجهة الرسومية. تشترك المداخل الأربعة في قائمة أدوات واحدة ومجموعة واحدة من نماذج الطلب، فلا تصان أوصاف المعاملات على انفراد.

## النطاق

موجهة إلى المطورين الذين يحتاجون خوارزميات المدارات السيزلونية من برنامج Python أو سطر الأوامر أو عميل MCP. وتشمل القدرات الرئيسية:

- تصميم مدارات CR3BP وتوليد عائلات المدارات، بما في ذلك أنواع Halo وNRHO وDRO وLyapunov وLissajous والمدارات القمرية المنخفضة والمدارات القريبة من الأرض.
- تصحيح الإيفيميريس وانتشار المدارات ومصفوفات انتقال الحالة وكشف الأحداث ونماذج القوى العالية الدقة.
- Lambert والتحويلات منخفضة الطاقة والتصميم الأولي بالدفع المنخفض والبحث الشبكي MGA وتنقيح سلاسل التحويل.
- محاكاة الحفاظ على المدار وتحويلات الإحداثيات الزمكانية وكتالوج المدارات وتحليل مناطق الفضاء السيزلوني.

بعض قدرات CR3BP الصرفة لا تحتاج نوى SPICE. أما التصميم بالإيفيميريس والانتشار وتحويلات الإحداثيات ونماذج القوى العالية الدقة فتحتاج إليها.

## التثبيت

تنشر الإصدارات حزم wheel فقط ولا تنشر sdist. التثبيت من PyPI العام:

```bash
uv pip install e2m2e
```

تدعم حزم wheel العامة الحالية linux x86_64 و windows x86_64. وتشترط حزم Linux إصدار glibc 2.35 أو أحدث وتستخدم واجهة abi3 في Python 3.10 لتغطي Python 3.10 حتى 3.13. مصفوفة المنصات وعملية الإصدار في [docs/release.rst](docs/release.rst).

لا تضم حزمة wheel نوى SPICE. نزل النوى المطلوبة من [e2m2e-assets](https://jihulab.com/cislunarspace/e2m2e-assets) واضبط:

```bash
export SPICE_KERNEL_DIR=/path/to/kernels
```

للتطوير من الشيفرة المصدرية:

```bash
git clone https://github.com/ouyangjiahong26/e2m2e.git
cd e2m2e
make dev
```

`make dev` يهيئ تبعيات Python وCSPICE ونوى SPICE وإضافة Rust. ويحتاج مستخدمو Windows إلى `make`، مثل Scoop:

```powershell
scoop install make
```

## البدء السريع

الاستدعاء التالي يصمم مدار Halo سيزلوني عند L2 وينشره سبعة أيام:

```python
from e2m2e.api import Facade

result = Facade().design_orbit(
    orbit_type="halo",
    collinear_point=2,
    amplitude=30000.0,
    epoch=[2024, 1, 1, 0, 0, 0.0],
    duration=7.0 * 86400.0,
)

print(result.status)
print(result.initial_state)
```

`initial_state` هو حالة GCRS بعد تصحيح الإيفيميريس في الحقبة المطلوبة، بوحدات km و km/s. وتصف صفحات المرجع في موقع التوثيق نموذج الاستجابة الكامل والنطاقات الصالحة وحالات الفشل.

## اختيار أداة حسب المهمة

| المهمة | المدخل |
| --- | --- |
| تصميم مدار واحد | `Facade.design_orbit` |
| توليد عائلات المدارات والاستعلام عنها | `Catalog.orbit_family_generation`، `Catalog.catalog_query` |
| نشر مدار | `Facade.orbit_propagation` |
| تصميم تحويل | `Facade.transfer_design`، `Facade.low_thrust_preliminary` |
| محاكاة الحفاظ على المدار | `Facade.control_orbit` |
| تحويل الإحداثيات والزمن | `Facade.spacetime_transform` |
| تحليل مناطق الفضاء السيزلوني | `Spatiography` |

تولد `tool_inventory(Facade())` قائمة الأدوات الكاملة. ولا ينبغي للمستدعي أن يحتفظ بقائمة ثابتة ثانية. وتولد نماذج الطلب نفسها مساعدة سطر الأوامر ومخطط MCP.

## كيفية الاستدعاء

### Python API

```python
from e2m2e.api import Facade

facade = Facade()
result = facade.valid_ranges()
```

### CLI

تتحول الشرطات السفلية في أسماء الأدوات إلى شرطات:

```bash
e2m2e design-orbit --help
e2m2e orbit-propagation --help
```

### MCP

ثبت تبعيات MCP الاختيارية:

```bash
uv pip install "e2m2e[mcp]"
e2m2e mcp-serve
```

سجل `e2m2e mcp-serve` خادم stdio في عميل MCP. وتعمل المهام الطويلة في عملية worker منفصلة، ويلغى العمل بإنهاء تلك العملية.

### GUI sidecar

لتشغيل sidecar عبر stdio نفذ:

```bash
e2m2e serve-stdio
```

يستخدم sidecar وMCP وسطر الأوامر البيانات الوصفية نفسها للأدوات والمغلف النصي نفسه. وتنقل المصفوفات الكبيرة بصيغة الإطار `E2M2` المشتركة في المستودع.

## التوثيق وتنظيم الشيفرة

موقع التوثيق منظم حسب المهمة ويغطي التثبيت وتصميم المدارات والانتشار والتحويلات والكتالوج وتحليل المناطق وتحويلات الإحداثيات واستكشاف الأخطاء:

```bash
make docs
```

قرارات البنية في [docs/adr/](docs/adr/)، والمصطلحات في [GLOSSARY.md](GLOSSARY.md). و[جولة في المستودع](docs/guide/concepts.md) نقطة بداية مناسبة لقراءة الشيفرة.

الطبقات هي: `e2m2e/data/` يوفر الثوابت وبيانات النوى، وcrates في Rust تحمل المسارات العددية، و`e2m2e/algorithm/` ينظم مسائل المجال، و`e2m2e/api/` يحدد حدود الاستدعاء. و`e2m2e/mbse/` نظام فرعي مستقل لنماذج هندسة الأنظمة.

## التطوير والتحقق

```bash
make dev
make test-python
make test-rust
make check
```

لا تشغل `uv sync` مجردا. أوامر Python في المشروع تستخدم `uv run --no-sync`. وأوامر التطوير وعلامات الاختبار وفحوص البنية في [AGENTS.md](AGENTS.md).

## المساهمة والإصدار والترخيص

إجراءات المساهمة في [CONTRIBUTING.md](CONTRIBUTING.md). وملفات مصدر ملاحظات الإصدار والقالب اللاحق في [docs/releases/](docs/releases/).

الترخيص Apache License 2.0 وشروطه في [LICENSE](LICENSE). ويخضع `crates/e2m2e-levelset` وناتج بنائه أيضا لترخيص ACM غير التجاري المذكور هناك، وإشعارات المكونات الخارجية في [NOTICE](NOTICE).

إذا أفاد e2m2e بحثك فاستشهد به:

```bibtex
@software{e2m2e,
  title = {e2m2e: Earth to Moon, Moon to Earth Transfer Orbit Design Library},
  author = {ouyangjiahong},
  url = {https://github.com/ouyangjiahong26/e2m2e},
  version = {5.13.0},
  year = {2026},
}
```

للخلفية راجع [دليل الفضاء السيزلوني](https://cislunarspace.cn) الذي يصونه المؤلف نفسه.
