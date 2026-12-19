# RCR 出口的回流稳定化

在已有 RCR 出口的算例中，可同时指定

```yaml
fsi:
  backflow_stabilization: 0.2
  backflow_on_rcr: true
```

默认关闭 `backflow_on_rcr`，保留已有输入只在给定压力面施加稳定项的行为。系数为零时两类面的回流稳定项都为零。非零系数、有 RCR 出口且开启此选项时，物理检查点签名发生变化。

设相对速度 $w=u-v_{mesh}$，当前外法向为 $n$，在流体动量残量上增加

$$
-\int_{\Gamma_{RCR}} N_a\,\rho\beta\min(w\cdot n,0) w\, dA .
$$

该项只在局部逆流时起作用。符号按照外流为正约定，使用当前表面的三点积分。压力未知量仍由独立的 RCR 方程耦合，给定压力面上的载荷不会再次施加到 RCR 面。残量、自动微分切线和缓存的切线作用共用两类面的回流判据。

两个选项控制出口回流项。[外壁支承的方向](FSI_WALL_SUPPORT.md)单独设置。启用回流不改变电容积分、流体稳定化模型或外壁材料。在跨程序对照时还需单独核对压力取值时刻、体积分和网格速度。

验证见 `tests/verify_fsi_element.cpp` 的 `verify_pressure_face_backflow`。在 RCR 试验中给其他压力面设置非零压力，对两种速度方向比较端口面和零载荷给定压力面的残量、切线及其作用。
