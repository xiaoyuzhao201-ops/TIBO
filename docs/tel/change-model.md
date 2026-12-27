# TEL 0.2 差分描述

[结构校验器](../../tibo/change_model.py)在 JSON Schema 校验后读取一条 change 与全局 ID 索引。它只检查元数据、区间和状态标签，不执行变换。输入保留原样。描述有据可查、坐标准确和存在一次历史发生是三个不同的判断。

## 坐标、方向与证据

主记录给出 reference、start、end、orientation。reference 指向有版本和长度的参考。所有嵌套位置继承主记录的 0-based-half-open 体系，均在各自参考的正向坐标下满足 0 ≤ start ≤ end ≤ length。orientation 取 + 或 -，负向也不交换数值端点。宽度为 end − start。嵌套位置的字母表须与主参考一致。参考字母表相同不保证同源。

before 和 after 表示描述所采用的有序两端。observed 只记录比较方向，不能据此指定祖先。inferred 表示有历史解释的主张，仍须另查其证据和定位。未知前态不能用参考内容自动补全。缺少历史方向时可按明示的比较基准记为 observed。若连比较方向都无法陈述，应保留原观察及证据，不构造定向差分。

## 八类记录

令 n 为主区间宽度。除 insertion 要求 n = 0 外，所有类型均要求 n > 0。以下长度是描述中的符号数，不涉及序列解读。

| kind | 两端的含义及约束 | 额外字段 |
| --- | --- | --- |
| substitution | 两端宽度均为 n。若两端都只能取同一确定标签，拒绝无变化记录 | 无 |
| insertion | 起点为空，结果宽度为正 | 无 |
| deletion | 起点宽度为 n，结果为空 | 无 |
| duplication | 描述来源与新副本，各宽 n，可有相同标签 | destination |
| inversion | 同一区间两侧方向相反，各宽 n。方向反转由类型声明，不根据标签相似性推算 | 无 |
| translocation | 来源与移位对象各宽 n，可有相同标签 | destination |
| copy_number | 两侧为该主区间的非负整数拷贝数。两个确定计数不可相等 | 无 |
| rearrangement | 主区间为被替代范围，起点宽 n，结果宽为全部来源段宽度之和 | segments |

destination 是 `{reference, start, end, orientation}`，指向目标参考的间隙，start = end。目标方向由其 orientation 明示。同参考的目标不能严格落在来源内部。允许复制紧邻来源，易位的间隙不能等于来源边界。

segments 按目标中的阅读顺序列出至少两个非空来源区间，每项结构与 destination 相同。可跨参考。同一参考内的来源段互不重叠。若仅把原区间按原方向切成连续几段且顺序未变，校验拒绝。含重复使用同一段的复合主张需要拆分或另存证据。这里不定义复杂断点的执行规则。

两种扩展字段只在表中指定的类型出现。每个嵌套 reference 独立进入引用图。对同一主区间，目标间隙、来源顺序和嵌套方向都影响描述比较，详见[事件查询](../theory/event-operations.md)。

## 状态支持范围

- literal 给出确定标签。非计数类型以 Unicode 码点计长度，空标签可表示确定的零宽结果。
- unknown 不补值，也不等于零。即使标签未知，主区间和类型自身的约束仍然有效。
- candidates 无默认权重。distribution 的每个权重位于 [0,1]，总和与 1 的绝对误差不超过 10⁻¹⁰。每项标签都检查格式和长度，零权重项不计入有效支持集。
- interval 是含端点的非负整数范围。copy_number 表示计数范围，其他类型表示长度范围。固定宽度时上下界均须等于该宽度。插入后长度下界至少为 1。
- partial 的 known 为已知片段，detail 说明未知部分。已知部分不能超过固定宽度。计数的已知片段只含十进制数字。
- 计数确定值、候选和分布键均采用十进制字符串，除零本身外无前导零。两端的可能值有交集时不能自动据此认定发生了变化。两侧都只支持同一值时，替换和拷贝数变化记录会被拒绝。

[测试夹具](../../tests/test_change_model.py)仅使用抽象符号。可用 `.venv/bin/python -B -m unittest tests.test_change_model tests.test_event_ops` 核验。
