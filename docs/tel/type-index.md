# TEL 0.16.0　集合与记录类型

[语言说明](README.md) · [结构定义](tel.schema.json) · [生成程序](../../tools/language_reference.py)

该索引从不同修订版的集合定义逐项生成。单条记录选择一种结构。必填和可选列只概括记录的直接字段。条件约束、嵌套字段、枚举和引用请看机器规范与语义校验器。行式的 `id` 放在 JSON 对象前。

## 修订版对照

| 语言版本 | 集合数 | 新增集合 | 更换记录类型的集合 |
|---|---:|---|---|
| 0.1.1 | 12 | `sources`、`evidence`、`taxa`、`trees`、`nodes`、`observations`、`references`、`changes`、`events`、`placements`、`relations`、`metrics` | — |
| 0.1.2 | 12 | — | — |
| 0.1.3 | 13 | `reticulations` | — |
| 0.2.0 | 26 | `traits`、`organisms`、`populations`、`genealogies`、`lineages`、`states`、`homologies`、`structures`、`hypotheses`、`projections`、`temporal`、`matrices`、`reconstructions` | `observations`、`references`、`changes`、`events` |
| 0.3.0 | 26 | — | `matrices`、`reconstructions` |
| 0.4.0 | 27 | `extents` | `reconstructions` |
| 0.5.0 | 28 | `ensembles` | `metrics` |
| 0.6.0 | 28 | — | `metrics`、`ensembles` |
| 0.7.0 | 29 | `inferences` | `ensembles` |
| 0.8.0 | 29 | — | `evidence`、`events` |
| 0.9.0 | 29 | — | `ensembles` |
| 0.10.0 | 29 | — | `genealogies`、`matrices`、`reconstructions`、`inferences` |
| 0.11.0 | 30 | `extensions` | — |
| 0.12.0 | 30 | — | `extensions` |
| 0.13.0 | 30 | — | `extensions` |
| 0.14.0 | 30 | — | `ensembles` |
| 0.15.0 | 32 | `assemblies`、`spectra` | — |
| 0.16.0 | 44 | `evidenceFiles`、`registrations`、`studyPlans`、`classifications`、`memberSets`、`reidentifications`、`quartetPanels`、`branchDecisions`、`quartetTransitions`、`historyProfiles`、`formProfiles`、`researchBundles` | — |

早期版某些语义约束由版本号决定，例如 0.1.2 的区间类型。表中只列集合和直接记录类型名的变化。

## 现行集合索引

[sources](#sources) · [evidence](#evidence) · [taxa](#taxa) · [trees](#trees) · [nodes](#nodes) · [observations](#observations) · [references](#references) · [changes](#changes) · [events](#events) · [placements](#placements) · [relations](#relations) · [metrics](#metrics) · [reticulations](#reticulations) · [traits](#traits) · [organisms](#organisms) · [populations](#populations) · [genealogies](#genealogies) · [lineages](#lineages) · [states](#states) · [homologies](#homologies) · [structures](#structures) · [hypotheses](#hypotheses) · [projections](#projections) · [temporal](#temporal) · [matrices](#matrices) · [reconstructions](#reconstructions) · [extents](#extents) · [ensembles](#ensembles) · [inferences](#inferences) · [extensions](#extensions) · [assemblies](#assemblies) · [spectra](#spectra) · [evidenceFiles](#evidenceFiles) · [registrations](#registrations) · [studyPlans](#studyPlans) · [classifications](#classifications) · [memberSets](#memberSets) · [reidentifications](#reidentifications) · [quartetPanels](#quartetPanels) · [branchDecisions](#branchDecisions) · [quartetTransitions](#quartetTransitions) · [historyProfiles](#historyProfiles) · [formProfiles](#formProfiles) · [researchBundles](#researchBundles)

### sources

| 记录类型 | 必填 | 可选 |
|---|---|---|
| `citation` | `id`、`title`、`authors`、`year`、`locator`、`url`、`version`、`license`、`method`、`scope`、`group` | `dependsOn` |

### evidence

| 记录类型 | 必填 | 可选 |
|---|---|---|
| `line08` | `id`、`source`、`where`、`note`、`basis`、`stance`、`extraction`、`review` | `records` |

### taxa

| 记录类型 | 必填 | 可选 |
|---|---|---|
| `taxon` | `id`、`evidence`、`latin`、`rank`、`label`、`aliases` | `family` |

### trees

| 记录类型 | 必填 | 可选 |
|---|---|---|
| `tree` | `id`、`evidence`、`title`、`description`、`short`、`scope`、`model` | — |

### nodes

| 记录类型 | 必填 | 可选 |
|---|---|---|
| `node` | `id`、`tree`、`parent`、`label` | `taxon`、`extra`、`disputed`、`times` |

### observations

| 记录类型 | 必填 | 可选 |
|---|---|---|
| `materialObservation` | `id`、`evidence`、`taxon`、`trait`、`value`、`note` | `material`、`sampled` |

### references

| 记录类型 | 必填 | 可选 |
|---|---|---|
| `reference` | `id`、`evidence`、`version`、`alphabet`、`accession`、`length` | — |
| `partialReference` | `id`、`evidence`、`version`、`alphabet`、`assembly`、`region`、`length`、`reason` | — |

### changes

| 记录类型 | 必填 | 可选 |
|---|---|---|
| `detailedChange` | `id`、`evidence`、`reference`、`start`、`end`、`system`、`orientation`、`kind`、`before`、`after`、`meaning` | `homology`、`external`、`destination`、`segments` |

### events

| 记录类型 | 必填 | 可选 |
|---|---|---|
| `event2` | `id`、`evidence`、`title`、`claim`、`gap`、`kind`、`level`、`knowledge`、`taxa` | `changes`、`observations`、`times`、`organisms` |
| `lineageEvent` | `id`、`evidence`、`title`、`claim`、`gap`、`kind`、`level`、`knowledge`、`taxa`、`lineage`、`location`、`reportedAs`、`source` | `times` |

### placements

| 记录类型 | 必填 | 可选 |
|---|---|---|
| `placement` | `id`、`evidence`、`event`、`tree`、`nodes`、`mode`、`note` | — |

### relations

| 记录类型 | 必填 | 可选 |
|---|---|---|
| `relation` | `id`、`evidence`、`from`、`to`、`predicate`、`note` | `warrant` |

### metrics

| 记录类型 | 必填 | 可选 |
|---|---|---|
| `metric` | `id`、`evidence`、`target`、`axis`、`measure`、`value`、`method`、`definition` | — |
| `locusMetric` | `id`、`evidence`、`target`、`axis`、`measure`、`value`、`method`、`definition`、`ensemble` | — |
| `unresolvedMetric` | `id`、`evidence`、`target`、`axis`、`measure`、`value`、`method`、`definition`、`ensemble` | — |

### reticulations

| 记录类型 | 必填 | 可选 |
|---|---|---|
| `reticulation` | `id`、`evidence`、`tree`、`donor`、`recipient`、`gamma`、`model`、`note` | — |

### traits

| 记录类型 | 必填 | 可选 |
|---|---|---|
| `trait` | `id`、`evidence`、`label`、`domain`、`definition` | `missing`、`ontology` |

### organisms

| 记录类型 | 必填 | 可选 |
|---|---|---|
| `organism` | `id`、`evidence`、`taxon`、`label`、`kind` | `references` |

### populations

| 记录类型 | 必填 | 可选 |
|---|---|---|
| `population` | `id`、`evidence`、`taxon`、`scope` | `members` |

### genealogies

| 记录类型 | 必填 | 可选 |
|---|---|---|
| `genealogy` | `id`、`evidence`、`title`、`scope`、`treeFile`、`sampleFile`、`treeDigest`、`sampleDigest`、`sampleCount`、`nodeCount`、`interpretation` | `uses`、`timeFile`、`timeDigest` |
| `forest` | `id`、`evidence`、`title`、`scope`、`treeFile`、`sampleFile`、`treeDigest`、`sampleDigest`、`sampleCount`、`nodeCount`、`interpretation`、`format`、`boundary`、`blockCount` | `uses`、`restrictionOf` |

### lineages

| 记录类型 | 必填 | 可选 |
|---|---|---|
| `lineage` | `id`、`evidence`、`label`、`scope` | `node`、`genealogy`、`anchor`、`taxa`、`parents` |

### states

| 记录类型 | 必填 | 可选 |
|---|---|---|
| `biologicalState` | `id`、`evidence`、`subject`、`trait`、`value`、`status`、`note` | `observations`、`reconstruction` |

### homologies

| 记录类型 | 必填 | 可选 |
|---|---|---|
| `homology` | `id`、`evidence`、`from`、`to`、`sourceStart`、`sourceEnd`、`targetStart`、`targetEnd`、`orientation`、`mode` | — |

### structures

| 记录类型 | 必填 | 可选 |
|---|---|---|
| `structure` | `id`、`evidence`、`kind`、`meaning`、`references`、`direction`、`stateBefore`、`stateAfter`、`context`、`uncertainty`、`size` | `reportedPoint`、`junctions`、`events`、`observations`、`nestedIn` |

### hypotheses

| 记录类型 | 必填 | 可选 |
|---|---|---|
| `hypothesis` | `id`、`evidence`、`title`、`claim`、`prediction`、`test`、`basis`、`targets` | `alternatives`、`contrary` |

### projections

| 记录类型 | 必填 | 可选 |
|---|---|---|
| `projection` | `id`、`evidence`、`event`、`lineage`、`status`、`note` | `matches` |

### temporal

| 记录类型 | 必填 | 可选 |
|---|---|---|
| `temporal` | `id`、`evidence`、`subject`、`method`、`unit`、`kind` | `younger`、`older`、`calibration`、`points` |

### matrices

| 记录类型 | 必填 | 可选 |
|---|---|---|
| `matrix` | `id`、`evidence`、`genealogy`、`anchor`、`file`、`digest`、`sampleCount`、`format`、`assumptions` | — |
| `alignedMatrix` | `id`、`evidence`、`genealogy`、`sourceMatrix`、`anchor`、`file`、`digest`、`sampleCount`、`format`、`assumptions` | — |
| `tipMatrix` | `id`、`evidence`、`genealogy`、`anchor`、`file`、`digest`、`sampleCount`、`format`、`assumptions`、`traits` | — |

### reconstructions

| 记录类型 | 必填 | 可选 |
|---|---|---|
| `reconstruction` | `id`、`evidence`、`tree`、`trait`、`states`、`observations`、`code`、`method`、`assumptions` | `costs`、`root`、`prior`、`transitions` |
| `matrixModel` | `id`、`evidence`、`matrix`、`trait`、`states`、`scope`、`field`、`method`、`costs`、`assumptions` | `root` |
| `clockModel` | `id`、`evidence`、`matrix`、`trait`、`states`、`scope`、`field`、`method`、`clock`、`prior`、`assumptions` | — |
| `softModel` | `id`、`evidence`、`matrix`、`trait`、`states`、`scope`、`field`、`method`、`costs`、`assumptions` | `root` |
| `jointModel` | `id`、`evidence`、`extent`、`anchor`、`matrices`、`trait`、`file`、`digest`、`format`、`states`、`scope`、`field`、`method`、`costs`、`assumptions` | `root` |
| `tipModel` | `id`、`evidence`、`matrix`、`trait`、`states`、`method`、`costs`、`assumptions` | `root` |

### extents

| 记录类型 | 必填 | 可选 |
|---|---|---|
| `extent` | `id`、`evidence`、`format`、`reference`、`focal`、`consensus`、`inputs`、`registryFile`、`registryDigest`、`file`、`digest`、`recordCount`、`interpretation`、`settings` | — |

### ensembles

| 记录类型 | 必填 | 可选 |
|---|---|---|
| `ensemble` | `id`、`evidence`、`reference`、`format`、`locusCount`、`externalCount`、`assumptions`、`files` | — |
| `polyEnsemble` | `id`、`evidence`、`reference`、`format`、`locusCount`、`externalCount`、`assumptions`、`files` | `contractionOf` |
| `recount` | `id`、`evidence`、`reference`、`format`、`locusCount`、`externalCount`、`assumptions`、`files`、`recountOf` | — |
| `inducedPanel` | `id`、`evidence`、`reference`、`format`、`locusCount`、`externalCount`、`assumptions`、`files`、`inducedFrom` | `contractionOf` |
| `observedPanel` | `id`、`evidence`、`reference`、`format`、`locusCount`、`externalCount`、`assumptions`、`files`、`selectedFrom`、`criterion`、`coverage` | — |

### inferences

| 记录类型 | 必填 | 可选 |
|---|---|---|
| `fit` | `id`、`evidence`、`format`、`ensemble`、`screened`、`comparisons`、`pivot`、`clusters`、`partitions`、`objective`、`score`、`total`、`solutions`、`assumptions`、`files` | — |
| `conditionalFit` | `id`、`evidence`、`format`、`ensemble`、`screened`、`comparisons`、`pivot`、`clusters`、`partitions`、`objective`、`score`、`total`、`solutions`、`assumptions`、`files`、`boundary`、`traceback`、`retention` | — |

### extensions

| 记录类型 | 必填 | 可选 |
|---|---|---|
| `extension13` | `id`、`evidence`、`format`、`reference`、`focal`、`anchor`、`inputs`、`panels`、`primary`、`consensus`、`recordCount`、`candidateSet`、`retention`、`variants`、`interpretation`、`files` | `fit`、`conditioned`、`supplement`、`compatible`、`agreement`、`bundled`、`guarded`、`combined`、`coinsertions` |

### assemblies

| 记录类型 | 必填 | 可选 |
|---|---|---|
| `assembly` | `id`、`evidence`、`format`、`domains`、`reference`、`panels`、`consensus`、`units`、`supplements`、`shared`、`groups`、`trials`、`retention`、`criterion`、`assumptions`、`files` | — |

### spectra

| 记录类型 | 必填 | 可选 |
|---|---|---|
| `spectrum` | `id`、`evidence`、`format`、`assembly`、`extent`、`control`、`group`、`matrices`、`traits`、`trials`、`conditioning`、`missing`、`assumptions`、`files` | — |

### evidenceFiles

| 记录类型 | 必填 | 可选 |
|---|---|---|
| `evidenceFile` | `id`、`evidence`、`file`、`media`、`compression`、`digestOf`、`digest`、`bytes` | `columns`、`rowCount`、`keys` |

### registrations

| 记录类型 | 必填 | 可选 |
|---|---|---|
| `registration` | `id`、`evidence`、`policy`、`table`、`unitColumn`、`reference`、`recordCount`、`anchorCount`、`unitCount`、`universe`、`partition`、`anchors` | `predecessor` |

### studyPlans

| 记录类型 | 必填 | 可选 |
|---|---|---|
| `studyPlan` | `id`、`evidence`、`version`、`title`、`method`、`geometry`、`prior`、`bindings` | `registration`、`alternateRegistrations`、`criterion`、`scopes` |

### classifications

| 记录类型 | 必填 | 可选 |
|---|---|---|
| `classification` | `id`、`evidence`、`study`、`registration`、`topology`、`root`、`terminals`、`groups`、`space`、`layer`、`window` | `contractionOf`、`projectionOf`、`membershipView`、`memberColumns` |

### memberSets

| 记录类型 | 必填 | 可选 |
|---|---|---|
| `memberSet` | `id`、`evidence`、`space`、`records`、`signature` | — |

### reidentifications

| 记录类型 | 必填 | 可选 |
|---|---|---|
| `reidentification` | `id`、`evidence`、`study`、`group`、`original`、`target`、`state` | `blockers`、`olderViews`、`derivedViews`、`addedAnchors`、`model`、`common`、`onlyGroup`、`onlyOther`、`opponent` |

### quartetPanels

| 记录类型 | 必填 | 可选 |
|---|---|---|
| `quartetPanel` | `id`、`evidence`、`study`、`matrix`、`measurements`、`digest`、`x`、`z`、`y`、`d`、`windows` | — |

### branchDecisions

| 记录类型 | 必填 | 可选 |
|---|---|---|
| `branchDecision` | `id`、`evidence`、`study`、`group`、`node`、`working`、`strict`、`starting`、`priorStrict`、`sourceStrict`、`earlierDispute`、`projection`、`visible`、`opponents`、`tests`、`matched`、`native`、`decision`、`keepWorking`、`keepStrict`、`comparisons`、`extensions` | `halves` |

### quartetTransitions

| 记录类型 | 必填 | 可选 |
|---|---|---|
| `quartetTransition` | `id`、`evidence`、`study`、`basis`、`test`、`claims`、`matchedLeft`、`matchedRight`、`nativeLeft`、`nativeRight`、`loci`、`usable`、`choices`、`stable`、`switched`、`toUnresolved`、`fromUnresolved`、`unresolved`、`minimumSwitches`、`first` | `directMean`、`directMinimum` |

### historyProfiles

| 记录类型 | 必填 | 可选 |
|---|---|---|
| `historyProfile` | `id`、`evidence`、`study`、`view`、`traitCode`、`coverage`、`observed`、`unknown`、`observations`、`root`、`costGain`、`costLoss` | `classification`、`score`、`sampling`、`stateCounts`、`optima` |

### formProfiles

| 记录类型 | 必填 | 可选 |
|---|---|---|
| `formProfile` | `id`、`evidence`、`study`、`view`、`traitCode`、`coverage`、`observed`、`unknown`、`observations`、`root`、`cost`、`score`、`sampling`、`stateCounts`、`optima` | `classification` |

### researchBundles

| 记录类型 | 必填 | 可选 |
|---|---|---|
| `researchBundle` | `id`、`evidence`、`profile`、`publicRelease`、`parent`、`plans`、`registrations`、`classifications`、`content`、`closed` | — |
