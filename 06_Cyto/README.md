# Cytoscape Network Visualization Directory (`06_Cyto`)

This directory contains the Cytoscape session of Figure 5 and the node and edge tables of the Louvain module hierarchy.

---

## ⚙️ Generation Script

* **[Cyto.R](./Cyto.R)**: The core data preprocessing and network transformation engine. It parses multi-level module relationships (`clustid2Module2Step.RDS`), calculates overlapping gene intersections between modules across different analytical steps, performs hierarchical grouping, filters out redundant/unchanged modules, and outputs the final structured tables required for Cytoscape visualization.

---

## 📂 Included Files Description

* **[Module(Cyto)_relation_node.txt](./Module(Cyto)_relation_node.txt)**
  * **Description:** Table of the 617 Louvain modules (size, core-gene ratio, functional annotation, colours).
  * **Purpose:** Start table of the Figure 5 layout (`02_units_groups_Figure5/32_fig5_layout.py`).
  * **Note:** `Group` is the community of the highest Louvain level (the pair-based groups of Figure S19), and `Region` and `SubRegion` were only used to order the layout. The groups and regions of the paper are in [`05_data/units_and_groups.csv`](../05_data/units_and_groups.csv).

* **[Module(Cyto)_relation_edge.txt](./Module(Cyto)_relation_edge.txt)**
  * **Description:** The hierarchical pan-network edge table defining the relationships between modules (`Source` and `Target`). It records interaction properties such as `Edge_type` (e.g., *Normal* or *Self_loop*), individual module sizes (`Source_size`, `Target_size`), and the calculated directional size proportion (`Source2Target_ratio`).
  * **Purpose:** Serves as the edge attribute source in Cytoscape to visualize multi-level module inclusion, hierarchical transitions, and overlap dynamics across different analytical steps.

* **[Figure5_new_Fig6regions.cys](./Figure5_new_Fig6regions.cys)**
  * **Description:** Cytoscape session of Figure 5: 302 units, 65 groups, and the Figure 6 subregion of each unit.
  * **Purpose:** Input of `02_units_groups_Figure5/Figure5_from_cys.py`, which draws the final Figure 5.
