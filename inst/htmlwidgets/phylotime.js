HTMLWidgets.widget({

  name: "phylotime",

  type: "output",

  factory: function(el, width, height) {
    return {
      renderValue: function(x) {
        el.innerHTML = "";

        var treeData = x.tree_data;
        var pcaData = x.pca_data;
        var subjects = x.subjects;
        var timeLabels = x.time_labels;
        var groups = x.groups;
        var palette = x.palette;
        var opts = x.opts;
        var colorMode = x.color_mode || null;
        var allSubjects = subjects;

        var groupNames = Object.keys(groups);
        var selectedSubjects = allSubjects.slice();

        // subject→color map for scatter-brush mode
        var subjectColorMap = null;
        // tracks whether the PCA brush has been used
        var pcaBrushed = false;

        // ─── Build DOM ───
        // Layout: left column = tree + PCA, right column = timesearcher
        var grid = document.createElement("div");
        grid.className = "phylotime-grid";
        el.appendChild(grid);

        // Left column: Tree cell (top)
        var treeCell = document.createElement("div");
        treeCell.className = "phylotime-grid-tree";
        grid.appendChild(treeCell);

        var hoverLabel = document.createElement("div");
        hoverLabel.className = "phylotime-hover-label";
        hoverLabel.innerHTML = "&nbsp;";
        treeCell.appendChild(hoverLabel);

        var phylobarDiv = document.createElement("div");
        phylobarDiv.className = "phylotime-tree";
        phylobarDiv.setAttribute("tabindex", "0");
        treeCell.appendChild(phylobarDiv);

        // Left column: PCA cell (bottom)
        var pcaCell = document.createElement("div");
        pcaCell.className = "phylotime-grid-pca";
        grid.appendChild(pcaCell);

        var pcaClearBtn = document.createElement("button");
        pcaClearBtn.textContent = "Clear brushes";
        pcaClearBtn.id = "pca-clear-btn";
        pcaClearBtn.className = "phylotime-btn";
        pcaCell.appendChild(pcaClearBtn);

        var pcaContainer = document.createElement("div");
        pcaContainer.id = "pca-container";
        pcaContainer.className = "phylotime-panel";
        pcaCell.appendChild(pcaContainer);

        var pcaSelected = document.createElement("div");
        pcaSelected.id = "pca-selected";
        pcaSelected.className = "phylotime-pca-info";
        pcaSelected.textContent = "(No samples selected)";
        pcaCell.appendChild(pcaSelected);

        // Right column: Timesearcher cell (full height)
        var tsCell = document.createElement("div");
        tsCell.className = "phylotime-grid-ts";
        grid.appendChild(tsCell);

        var tsStatus = document.createElement("div");
        tsStatus.className = "phylotime-ts-status";
        tsStatus.innerHTML = "Selected node: <em>(none)</em>";
        tsCell.appendChild(tsStatus);

        var tsContainer = document.createElement("div");
        tsContainer.className = "phylotime-panel phylotime-ts-container";
        tsCell.appendChild(tsContainer);

        // ─── State ───
        var selectedNodeValues = null, selectedNodeName = null;
        var hoveredValue = null, hoveredName = null, locked = false;
        var isTreeMode = colorMode === "tree";

        // ─── Timesearcher ───
        var tsChart = phylotime.create_abundance_timesearcher({
          container: tsContainer,
          allSubjects: allSubjects,
          days: timeLabels,
          colorMode: colorMode
        });

        function updateTS() {
          // In scatter brush or tree mode, wait for PCA brush before showing
          if ((colorMode === "scatter brush" || colorMode === "tree") && !pcaBrushed) {
            tsChart.clear();
            tsStatus.innerHTML = selectedNodeName
              ? "Selected node: <strong>" + selectedNodeName +
                "</strong> &middot; Brush the PCA to select subjects"
              : "Selected node: <em>(none)</em>";
            return;
          }
          tsChart.update(selectedNodeValues, selectedNodeName, selectedSubjects, subjectColorMap);
          tsStatus.innerHTML = selectedNodeName
            ? "Selected node: <strong>" + selectedNodeName +
              "</strong> &middot; " + selectedSubjects.length + " subjects"
            : "Selected node: <em>(none)</em>";
        }

        function updateTSMulti(lockedNodes) {
          // In tree mode, wait for PCA brush before showing
          if (!pcaBrushed) {
            tsChart.clear();
            if (lockedNodes.length > 0) {
              var names = lockedNodes.map(function(n) { return n.name; });
              tsStatus.innerHTML = "Selected nodes: <strong>" + names.join(", ") +
                "</strong> &middot; Brush the PCA to select subjects";
            } else {
              tsStatus.innerHTML = "Selected node: <em>(none)</em>";
            }
            return;
          }
          tsChart.update_multi(lockedNodes, selectedSubjects);
          if (lockedNodes.length > 0) {
            var names = lockedNodes.map(function(n) { return n.name; });
            tsStatus.innerHTML = "Selected nodes: <strong>" + names.join(", ") +
              "</strong> &middot; " + selectedSubjects.length + " subjects";
          } else {
            tsStatus.innerHTML = "Selected node: <em>(none)</em>";
          }
        }

        // ─── Tree ───
        var treeCtrl;
        if (isTreeMode) {
          treeCtrl = phylotime.init_tree_multicolor(phylobarDiv, treeData, {
            width: opts.tree_width || 500,
            height: opts.tree_height || 300,
            tx: 10, ty: 30,
            palette: palette,
            onHover: function(value, name) {
              hoverLabel.textContent = name || "\u00A0";
            },
            onLockedChange: function(lockedNodes) {
              updateTSMulti(lockedNodes);
            }
          });
        } else {
          treeCtrl = phylotime.init_tree(phylobarDiv, treeData, {
            width: opts.tree_width || 500,
            height: opts.tree_height || 300,
            tx: 10, ty: 30,
            palette: palette,
            onHover: function(value, name) {
              hoveredValue = value;
              hoveredName = name;
              hoverLabel.textContent = name || "\u00A0";
            },
            onLockToggle: function() {
              if (!locked && hoveredName) {
                locked = true;
                treeCtrl.set_locked(true);
                hoverLabel.textContent = "\uD83D\uDD12 " + hoveredName;
                selectedNodeValues = hoveredValue;
                selectedNodeName = hoveredName;
                updateTS();
              } else if (locked) {
                locked = false;
                treeCtrl.set_locked(false);
                if (hoveredName) hoverLabel.textContent = hoveredName;
              }
            }
          });
        }

        // ─── PCA ───
        // htmlwidgets serializes data.frames column-wise; init_pca expects
        // an array of row objects, so convert if needed.
        if (pcaData.points && !Array.isArray(pcaData.points)) {
          var keys = Object.keys(pcaData.points);
          var n = pcaData.points[keys[0]].length;
          var rows = [];
          for (var i = 0; i < n; i++) {
            var row = {};
            keys.forEach(function(k) { row[k] = pcaData.points[k][i]; });
            rows.push(row);
          }
          pcaData.points = rows;
        }

        var pcaTitle = groupNames.length > 1
          ? "PCA (" + groupNames.join(" + ") + ")"
          : "PCA";

        phylotime.init_pca(pcaContainer, pcaData, {
          allSubjects: allSubjects,
          title: pcaTitle,
          timeLabel: opts.time_label || "Time",
          colorMode: colorMode,
          onSubjectsChange: function(subjects, colorMap) {
            selectedSubjects = subjects;
            subjectColorMap = colorMap || null;
            pcaBrushed = true;
            if (isTreeMode) {
              var lockedNodes = treeCtrl.get_locked_nodes ? treeCtrl.get_locked_nodes() : [];
              updateTSMulti(lockedNodes);
            } else {
              updateTS();
            }
          }
        });
      },

      resize: function(width, height) {}
    };
  }
});
