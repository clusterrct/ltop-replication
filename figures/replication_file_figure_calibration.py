##########################################################
### Figure 2: A simple example of the inefficiency arising 
### from running individual-level regressions that ignore 
### across-cluster relationships
##########################################################

# Library
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

# Show axis labels and ticks
SHOW_AXIS_LABELS = True
TICK_LABELSIZE = 11

# Reproducibility
rng = np.random.default_rng(12345)

# -----------------------------
# Simulation parameters (DGP)
# -----------------------------
G = 5
treated_clusters = np.arange(0, 4)  # clusters 0..3 treated
control_cluster = 4                 # cluster 4 (zero-based) is "cluster 5"
n_per_cluster = 60

# Strong negative within effect, mild positive between effect
beta_within = 1.5
a0 = 1.0
a1 = 0.3
x_within_sd = 0.6
eps_sd = 0.05

# Equally spaced cluster means: treated are 4 steps, control one more step right
base = -0.6
d = 0.4
xbar_vals = base + d * np.arange(G)

# -----------------------------
# Generate data
# -----------------------------
def simulate_cluster(xbar_g, n, rng):
    alpha_g = a0 + a1 * xbar_g
    x_g = rng.normal(loc=xbar_g, scale=x_within_sd, size=n)
    eps_g = rng.normal(loc=0.0, scale=eps_sd, size=n)
    # Within-cluster model: Ygi(1) = alpha_g - beta*(Xgi - X̄_g) + eps
    y1_g = alpha_g - beta_within * (x_g - xbar_g) + eps_g
    return x_g, y1_g

X_list, Y1_list, ids = [], [], []
for g in range(G):
    x_g, y1_g = simulate_cluster(xbar_vals[g], n_per_cluster, rng)
    X_list.append(x_g)
    Y1_list.append(y1_g)
    ids.extend([g] * n_per_cluster)

X = np.concatenate(X_list)
Y1 = np.concatenate(Y1_list)
cluster_id = np.array(ids)

# Cluster means under treatment
xbar = np.array([X[cluster_id == g].mean() for g in range(G)])
ybar1 = np.array([Y1[cluster_id == g].mean() for g in range(G)])

# Masks
mask_treated = np.isin(cluster_id, treated_clusters)
mask_control = (cluster_id == control_cluster)

# -----------------------------
# Fit models on treated data only
# -----------------------------
# Pooled individual OLS on treated units: Ygi ~ 1 + Xgi
Xt = X[mask_treated]
Yt = Y1[mask_treated]
X_design = np.column_stack([np.ones_like(Xt), Xt])
a_hat_pooled, b_hat_pooled = np.linalg.lstsq(X_design, Yt, rcond=None)[0]

# Cluster-mean OLS on treated clusters: Ȳg ~ 1 + X̄g
xbar_t = xbar[treated_clusters]
ybar_t = ybar1[treated_clusters]
Xmean_design = np.column_stack([np.ones_like(xbar_t), xbar_t])
a_hat_mean, b_hat_mean = np.linalg.lstsq(Xmean_design, ybar_t, rcond=None)[0]

# Treated-cluster average (no covariates)
treated_cluster_average = ybar_t.mean()

# Predictions for control cluster
xbar_5 = xbar[control_cluster]
true_ybar5_1 = ybar1[control_cluster]
pred_pooled = a_hat_pooled + b_hat_pooled * xbar_5
pred_meanreg = a_hat_mean + b_hat_mean * xbar_5
pred_diffmeans = treated_cluster_average

# -----------------------------
# Plotting helpers and styles
# -----------------------------
cluster_colors = ['#1b9e77', '#d95f02', '#7570b3', '#66a61e']  # colorblind-friendly
treated_marker = 'o'
control_marker = '^'

def line_from_model(ax, intercept, slope, x_min, x_max, **kwargs):
    xx = np.linspace(x_min, x_max, 200)
    yy = intercept + slope * xx
    ax.plot(xx, yy, **kwargs)

def label_line(ax, intercept, slope, x_loc, text, color, align='right', fontsize=10):
    """Place a label along a line y = intercept + slope * x at x = x_loc."""
    y_loc = intercept + slope * x_loc
    ha = {'right': 'right', 'left': 'left'}.get(align, 'right')
    ax.text(
        x_loc, y_loc, text, color=color, fontsize=fontsize, ha=ha, va='bottom',
        bbox=dict(facecolor='white', edgecolor='none', pad=0.2, alpha=0.85)
    )

def tiny_icon_legend_below(fig, ax, items, ncol=3, fontsize=12, bottom=0.22):
    """Tiny icon-only legend below the axes."""
    handles = []
    labels = []
    for item in items:
        if item['type'] == 'scatter':
            h = Line2D(
                [0], [0], marker=item.get('marker', 'o'),
                color='w',
                markerfacecolor=item.get('mfc', 'gray'),
                markeredgecolor=item.get('mec', 'gray'),
                markersize=item.get('ms', 6),
                linestyle='None', alpha=item.get('alpha', 1)
            )
        elif item['type'] == 'line':
            h = Line2D(
                [0], [0], color=item.get('color', 'k'),
                lw=item.get('lw', 2), linestyle=item.get('ls', '-')
            )
        else:
            continue
        handles.append(h)
        labels.append(item['label'])
    fig.legend(
        handles, labels, loc='lower center', bbox_to_anchor=(0.5, 0.02),
        ncol=ncol, frameon=True, fontsize=fontsize,
        handlelength=1.0, handletextpad=0.4, borderpad=0.2,
        labelspacing=0.2, columnspacing=0.6, markerscale=0.8
    )
    fig.subplots_adjust(bottom=bottom)

FIGSIZE = (8.5, 7.0)  # keep the same axes size

# Global axis limits for consistency
xmin = X.min() - 0.2
xmax = X.max() + 0.2
ymin = Y1.min() - 0.2
ymax = Y1.max() + 0.2

# -----------------------------
# Figure 1: Within/between (treated clusters only)
# -----------------------------
fig1, ax1 = plt.subplots(figsize=FIGSIZE)

for idx, g in enumerate(treated_clusters):
    mask_g = (cluster_id == g)
    x_g = X[mask_g]
    y1_g = Y1[mask_g]

    # Individuals (cluster-colored)
    ax1.scatter(
        x_g, y1_g, s=24, alpha=0.7,
        c=cluster_colors[idx], marker=treated_marker
    )

    # Within-cluster line: common slope -beta, anchored at sample mean (x̄_g, ȳ_g)
    slope_within = -beta_within
    xbar_samp = x_g.mean()
    ybar_samp = y1_g.mean()
    intercept_within = ybar_samp - slope_within * xbar_samp

    xx = np.linspace(x_g.min(), x_g.max(), 60)
    yy = intercept_within + slope_within * xx
    ax1.plot(xx, yy, color=cluster_colors[idx], linewidth=2)

# Cluster means (treated)
ax1.scatter(
    xbar_t, ybar_t, s=110, facecolors='white', edgecolors='black',
    marker='s', linewidths=1.5
)

ax1.set_xlim([xmin, xmax])
ax1.set_ylim([ymin, ymax])
if SHOW_AXIS_LABELS:
    ax1.set_xlabel(r"$X_{gi}$")
    ax1.set_ylabel(r"$Y_{gi}(1)$")
ax1.tick_params(labelsize=TICK_LABELSIZE)

# Tiny icon legend for shapes only
tiny_icon_legend_below(
    fig1, ax1,
    items=[
        {'type': 'scatter', 'label': 'Individuals (treated)', 'mfc': 'gray', 'mec': 'gray', 'ms': 6, 'alpha': 0.7},
        {'type': 'scatter', 'label': 'Cluster means', 'mfc': 'white', 'mec': 'black', 'ms': 7, 'marker': 's'}
    ],
    ncol=2, fontsize=14, bottom=0.22
)
fig1.savefig("fig_within_between.pdf", bbox_inches="tight")
fig1.savefig("fig_within_between.png", dpi=300, bbox_inches="tight")

# -----------------------------
# Figure 2: Pooled individual OLS (treated units only) with control equally spaced to the right
# -----------------------------
fig2, ax2 = plt.subplots(figsize=FIGSIZE)

# Individuals (treated) and control (unobserved)
ax2.scatter(Xt, Yt, s=22, alpha=0.5, c='gray', marker=treated_marker)
ax2.scatter(X[mask_control], Y1[mask_control], s=18, alpha=0.25, c='#AA3377', marker=control_marker)

# Pooled OLS line + inline label
line_from_model(ax2, a_hat_pooled, b_hat_pooled, xmin, xmax, color='gray', linewidth=3)
label_line(ax2, a_hat_pooled, b_hat_pooled, x_loc=xmax - 0.15, text="Indiv. pooled OLS", color='gray', align='right', fontsize=10)

# Mark X̄5, prediction and true Ȳ5(1)
ax2.axvline(xbar_5, color='black', linestyle=':', linewidth=1, label = r"\bar{X}_5")
ax2.scatter([xbar_5], [pred_pooled], s=120, facecolors='none', edgecolors='gray', marker='o', linewidths=2)
ax2.scatter([xbar_5], [true_ybar5_1], s=160, marker='*', color='#AA3377', edgecolors='black', linewidths=0.8)
ax2.plot([xbar_5, xbar_5], [pred_pooled, true_ybar5_1], color='#AA3377', linewidth=2)

ax2.set_xlim([xmin, xmax]); ax2.set_ylim([ymin, ymax])
if SHOW_AXIS_LABELS:
    ax2.set_xlabel(r"$X_{gi}$", fontsize = 14)
    ax2.set_ylabel(r"$Y_{gi}(1)$", fontsize = 14)
ax2.tick_params(labelsize=TICK_LABELSIZE)

# Tiny icon legend for point types only
tiny_icon_legend_below(
    fig2, ax2,
    items=[
        {'type': 'scatter', 'label': 'Individuals (treated)', 'mfc': 'gray', 'mec': 'gray', 'ms': 6, 'alpha': 0.7},
        {'type': 'scatter', 'label': 'Control treated (unobs.)', 'mfc': '#AA3377', 'mec': 'black', 'ms': 6, 'alpha': 0.3, 'marker': '^'},
        {'type': 'scatter', 'label': r"True $\bar{Y}_5(1)$", 'mfc': '#AA3377', 'mec': 'black', 'ms': 7, 'marker': '*'}
    ],
    ncol=3, fontsize=14, bottom=0.22
)
fig2.savefig("fig_pooled_individual_ols.pdf", bbox_inches="tight")
fig2.savefig("fig_pooled_individual_ols.png", dpi=300, bbox_inches="tight")

# -----------------------------
# Figure 3: Cluster-mean OLS and treated-cluster average (+ pooled OLS error),
#           including individual-level data and pooled OLS line
# -----------------------------
fig3, ax3 = plt.subplots(figsize=FIGSIZE)

# Points
ax3.scatter(Xt, Yt, s=18, alpha=0.35, c='gray', marker=treated_marker)
ax3.scatter(X[mask_control], Y1[mask_control], s=16, alpha=0.2, c='#AA3377', marker=control_marker)
ax3.scatter(xbar_t, ybar_t, s=110, facecolors='white', edgecolors='black', marker='s', linewidths=1.5)

# Lines: pooled OLS, cluster-mean OLS, treated average (inline labels)
line_from_model(ax3, a_hat_pooled, b_hat_pooled, xmin, xmax, color='gray', linewidth=2.5)
#label_line(ax3, a_hat_pooled, b_hat_pooled, x_loc=xmax - 0.15, text="Indiv. pooled OLS", color='gray', align='right', fontsize=10)

xmin_means = xbar_t.min() - 0.1; xmax_means = max(xbar_t.max(), xbar_5) + 0.1
line_from_model(ax3, a_hat_mean, b_hat_mean, xmin_means, xmax_means, color='tab:red', linewidth=3)
#label_line(ax3, a_hat_mean, b_hat_mean, x_loc=xmax_means - 0.02, text="Cluster-mean OLS", color='tab:red', align='right', fontsize=10)

ax3.hlines(treated_cluster_average, xmin_means, xmax_means, colors='black', linestyles='--', linewidth=2)
# ax3.text(xmax_means, treated_cluster_average, "Difference-in-Averages", color='black', fontsize=10,
#          ha='left', va='center', bbox=dict(facecolor='white', edgecolor='none', pad=0.2, alpha=0.85))

# Predictions and true value
ax3.scatter([xbar_5], [pred_meanreg], s=120, facecolors='none', edgecolors='tab:red', marker='o', linewidths=2)
ax3.scatter([xbar_5], [pred_diffmeans], s=120, facecolors='none', edgecolors='black', marker='D', linewidths=2)
ax3.scatter([xbar_5], [pred_pooled], s=120, facecolors='none', edgecolors='gray', marker='o', linewidths=2)
ax3.scatter([xbar_5], [true_ybar5_1], s=160, marker='*', color='#AA3377', edgecolors='black', linewidths=0.8)

###########
### labels
###########

# Cluster-mean OLS label (slightly above)
ax3.text(
    xbar_5 + 0.1,
    pred_meanreg ,
    "Cluster-mean OLS",
    color='tab:red',
    fontsize=10,
    ha='left',
    va='bottom',
    bbox=dict(facecolor='white', edgecolor='none', pad=0.2, alpha=0.85)
)

# Difference-in-Averages label (slightly below)
ax3.text(
    xbar_5 + 0.1,
    pred_diffmeans ,
    "Difference-in-Averages",
    color='black',
    fontsize=10,
    ha='left',
    va='top',
    bbox=dict(facecolor='white', edgecolor='none', pad=0.2, alpha=0.85)
)

# Indiv. pooled OLS label (slightly below)
ax3.text(
    xbar_5 + 0.1,
    pred_pooled,
    "Indiv. pooled OLS",
    color='gray',
    fontsize=10,
    ha='left',
    va='top',
    bbox=dict(facecolor='white', edgecolor='none', pad=0.2, alpha=0.85)
)

# Error segments
ax3.plot([xbar_5, xbar_5], [pred_meanreg, true_ybar5_1], color='tab:red', linewidth=2)
ax3.plot([xbar_5, xbar_5], [pred_diffmeans, true_ybar5_1], color='black', linewidth=2, linestyle='--')
ax3.plot([xbar_5, xbar_5], [pred_pooled, true_ybar5_1], color='gray', linewidth=2, linestyle=':')

ax3.set_xlim([xmin, xmax]); ax3.set_ylim([ymin, ymax])
if SHOW_AXIS_LABELS:
    ax3.set_xlabel(r"$X_{gi}$", fontsize = 14)
    ax3.set_ylabel(r"$Y_{gi}(1)$", fontsize = 14)
ax3.tick_params(labelsize=TICK_LABELSIZE)

# Tiny icon legend for shapes only
tiny_icon_legend_below(
    fig3, ax3,
    items=[
        {'type': 'scatter', 'label': 'Individuals (treated)', 'mfc': 'gray', 'mec': 'gray', 'ms': 6, 'alpha': 0.7},
        {'type': 'scatter', 'label': 'Control treated (unobs.)', 'mfc': '#AA3377', 'mec': 'black', 'ms': 6, 'alpha': 0.3, 'marker': '^'},
        {'type': 'scatter', 'label': 'Cluster means', 'mfc': 'white', 'mec': 'black', 'ms': 7, 'marker': 's'},
        {'type': 'scatter', 'label': r"True $\bar{Y}_5(1)$", 'mfc': '#AA3377', 'mec': 'black', 'ms': 7, 'marker': '*'}
    ],
    ncol=4, fontsize=14, bottom=0.24
)
fig3.savefig("fig_cluster_mean_ols_vs_avg.pdf", bbox_inches="tight")
fig3.savefig("fig_cluster_mean_ols_vs_avg.png", dpi=300, bbox_inches="tight")

plt.close('all')
