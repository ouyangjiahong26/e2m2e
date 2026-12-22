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

e2m2e مجموعة أدوات للفضاء السيزلوني تضم الخوارزميات اللازمة لمختلف المهام في الفضاء السيزلوني. أياً كانت المهمة في الفضاء السيزلوني، تجد الخوارزميات والقدرات المطلوبة في e2m2e وتُجمع حسب المهمة، وتُنفذ بطريقة مستقرة وعالية الدقة.

تُنظَّم الواجهة العامة حسب المهمة والقدرة: يُستخدم `design_orbit` لتصميم المدارات، و`orbit_propagation` للانتشار، و`control_orbit` للحفاظ على المدار، و`TimeFrameSystem` لتحويل الزمن والأطر المرجعية، و`Catalog` لكتالوج المدارات. تتوافر الأدوات نفسها عبر سطر الأوامر وMCP وsidecar للواجهة الرسومية. تشترك المداخل الأربعة في قائمة أدوات واحدة ومجموعة واحدة من نماذج الطلب، فلا تصان أوصاف المعاملات على انفراد.

## النطاق

موجهة إلى المطورين الذين يحتاجون خوارزميات لمهام الفضاء السيزلوني من برنامج Python أو سطر الأوامر أو عميل MCP. وتشمل القدرات الرئيسية:

- تصميم مدارات CR3BP وتوليد عائلات المدارات، بما في ذلك أنواع Halo وNRHO وDRO وLyapunov وLissajous والمدارات القمرية المنخفضة والمدارات القريبة من الأرض.
- تصحيح الإيفيميريس وانتشار المدارات ومصفوفات انتقال الحالة وكشف الأحداث ونماذج القوى العالية الدقة.
- تصميم التحويلات السيزلونية والمتساوية المركز الأرضية: Lambert وHohmann والمساعدة الجاذبية القمرية وحد الاستقرار الضعيف والمخروطيات الملتحمة والدفع المنخفض المستمر.
- محاكاة الحفاظ على المدار وتحويلات الإحداثيات الزمكانية وكتالوج المدارات.

يُصان تحليل تقسيمات الفضاء السيزلوني وسلسلة أدوات HJB ومستويات المجموعة والمساعدة الجاذبية بين الكواكب والتصميم الأولي للدفع المنخفض في مستودعات مستقلة: [e2m2e-spatiography](https://github.com/ouyangjiahong26/e2m2e-spatiography)، [e2m2e-hjb](https://github.com/ouyangjiahong26/e2m2e-hjb) و[e2m2e-interplanetary](https://github.com/ouyangjiahong26/e2m2e-interplanetary).

يتطلب الاستخدام المدعوم لـ e2m2e تجهيز نوى SPICE أولاً وفق دليل التثبيت.

## التثبيت

تنشر الإصدارات حزم wheel فقط ولا تنشر sdist. التثبيت من PyPI العام:

```bash
uv pip install e2m2e
```

تدعم حزم wheel العامة الحالية linux x86_64 و windows x86_64. وتشترط حزم Linux إصدار glibc 2.35 أو أحدث وتستخدم واجهة abi3 في Python 3.10 لتغطي Python 3.10 حتى 3.13. مصفوفة المنصات وعملية الإصدار في [docs/release.rst](docs/release.rst).

لا تضم حزمة wheel نوى SPICE. يجب تنزيل النوى من [e2m2e-assets](https://jihulab.com/cislunarspace/e2m2e-assets) قبل الاستخدام الأول واضبط:

```bash
export SPICE_KERNEL_DIR=/path/to/kernels
```

للتطوير من الشيفرة المصدرية:

```bash
git clone https://github.com/ouyangjiahong26/e2m2e.git
cd e2m2e
make dev
```

`make dev` يهيئ تبعيات Python وCSPICE ونوى SPICE الإلزامية وإضافة Rust، ويتوقف إذا فشل تنزيل النوى. ويحتاج مستخدمو Windows إلى `make`، مثل Scoop:

```powershell
scoop install make
```

## البدء السريع

الاستدعاء التالي يصمم مدار Halo سيزلوني عند L2 وينشره سبعة أيام:

```python
from e2m2e.api import DesignOrbitRequest, design_orbit

result = design_orbit(
    DesignOrbitRequest.model_validate(
        {
            "kind": "orbit_design",
            "shape": {
                "orbit_type": "halo",
                "collinear_point": 2,
                "amplitude": 30000.0,
            },
            "window": {
                "epoch": [2024, 1, 1, 0, 0, 0.0],
                "duration": 7.0 * 86400.0,
            },
        }
    )
)

orbit = result.members[0].orbit
print(orbit.status)
print(orbit.initial_state)
```

`initial_state` هو حالة GCRS بعد تصحيح الإيفيميريس في الحقبة المطلوبة، بوحدات km و km/s. وتصف صفحات المرجع في موقع التوثيق نموذج الاستجابة الكامل والنطاقات الصالحة وحالات الفشل.

## اختيار أداة حسب المهمة

| المهمة | المدخل |
| --- | --- |
| تصميم مدار واحد | `design_orbit` |
| توليد عائلات المدارات ومسحها والاستعلام عنها | `design_orbit`، `Catalog.catalog_query` |
| نشر مدار | `orbit_propagation` |
| تصميم تحويل | `design_orbit` |
| تحسين مسار متعدد الأجسام | `optimize_trajectory` |
| محاكاة الحفاظ على المدار | `control_orbit` |
| تحويل الإحداثيات والزمن | `TimeFrameSystem` |

تولد `tool_inventory(default_tool_providers())` قائمة الأدوات الكاملة. ولا ينبغي للمستدعي أن يحتفظ بقائمة ثابتة ثانية. وتولد نماذج الطلب نفسها مساعدة سطر الأوامر ومخطط MCP.

## كيفية الاستدعاء

### Python API

```python
from e2m2e.api import valid_ranges

result = valid_ranges()
print(result.status.name)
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

موقع التوثيق منظم حسب المهمة ويغطي التثبيت وتصميم المدارات والانتشار والتحويلات والكتالوج وتحويلات الإحداثيات واستكشاف الأخطاء:

```bash
make docs
```

اصطلاحات البنية في [docs/conventions.md](docs/conventions.md)، والمصطلحات في [GLOSSARY.md](GLOSSARY.md). و[جولة في المستودع](docs/guide/concepts.md) نقطة بداية مناسبة لقراءة الشيفرة.

الطبقات هي: `e2m2e/data/` يوفر الثوابت وبيانات النوى، وcrates في Rust تحمل المسارات العددية، و`e2m2e/algorithm/` ينظم مسائل المجال، و`e2m2e/api/` يحدد حدود الاستدعاء.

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

الترخيص Apache License 2.0 وشروطه في [LICENSE](LICENSE). وإشعارات المكونات الخارجية في [NOTICE](NOTICE).

إذا أفاد e2m2e بحثك فاستشهد به:

```bibtex
@software{e2m2e,
  title = {e2m2e: Earth to Moon, Moon to Earth Cislunar Toolset},
  author = {ouyangjiahong},
  url = {https://github.com/ouyangjiahong26/e2m2e},
  version = {5.13.0},
  year = {2026},
}
```

للخلفية راجع [دليل الفضاء السيزلوني](https://cislunarspace.cn) الذي يصونه المؤلف نفسه.
