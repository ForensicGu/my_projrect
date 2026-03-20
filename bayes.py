import pandas as pd
import numpy as np
from io import StringIO

# ============================================================
# 1. DBN
# ============================================================

raw = "input you data(for example:Soil__Acidimicrobiales	5	4	3	1	1	2)"

# ============================================================
# 2. 解析数据表
# ============================================================

df = pd.read_csv(StringIO(raw), sep="\t", header=None)
df.rename(columns={0: "node"}, inplace=True)
time_cols = [c for c in df.columns if c != "node"]

# 环境 & Order 解析
def parse_node(n):
    env, order = n.split("__", 1)
    return env, order

df["Env"] = df["node"].apply(lambda x: parse_node(x)[0])
df["Order"] = df["node"].apply(lambda x: parse_node(x)[1])

# 数值矩阵
ts = df[time_cols].astype(float).to_numpy()
nodes = df["node"].tolist()
envs = df["Env"].tolist()
orders = df["Order"].tolist()
n_nodes = len(nodes)

# ============================================================
# 3. 计算 lag-1 Pearson 时序依赖
# ============================================================

edges = []
for i in range(n_nodes):
    xi = ts[i, :-1]
    if np.all(xi == xi[0]): 
        continue
    for j in range(n_nodes):
        if i == j:
            continue
        yj = ts[j, 1:]
        if np.all(yj == yj[0]):
            continue
        corr = np.corrcoef(xi, yj)[0, 1]
        if not np.isnan(corr):
            edges.append((nodes[i], nodes[j], corr))

edges_df = pd.DataFrame(edges, columns=["source", "target", "corr"])

# 取强相关边
thr = 0.8
strong = edges_df[edges_df.corr.abs() >= thr].copy()

env_map = dict(zip(nodes, envs))
order_map = dict(zip(nodes, orders))

strong["source_env"] = strong["source"].map(env_map)
strong["target_env"] = strong["target"].map(env_map)

# ============================================================
# 4. 环境迁移统计（Soil → Gut → Body）
# ============================================================

env_counts = strong.groupby(["source_env", "target_env"]).size().reset_index(name="count")

# ============================================================
# 5. 计算 source
# ============================================================

outdeg = strong.groupby("source").size().rename("out_degree")
indeg = strong.groupby("target").size().rename("in_degree")
deg = pd.concat([outdeg, indeg], axis=1).fillna(0)
deg["Env"] = deg.index.map(env_map)
deg["Order"] = deg.index.map(order_map)
deg = deg.astype({"out_degree": int, "in_degree": int})

sources = deg[deg.in_degree == 0].sort_values("out_degree", ascending=False)
sinks = deg[deg.out_degree == 0].sort_values("in_degree", ascending=False)

# ============================================================
# 6. 输出边表
# ============================================================

edges_out = "dbn_edges_full.csv"
strong.to_csv(edges_out, index=False)

print("强边数量 =", len(strong))
print("\n环境之间迁移方向：")
print(env_counts)
print("\nTop Source：")
print(sources.head())
print("\nTop Sink：")
print(sinks.head())
print(f"\n候选方向边表已导出到： {edges_out}")
