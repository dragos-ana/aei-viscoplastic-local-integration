"""Plots error maps from given csv files"""

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import Normalize
from mpl_toolkits.axes_grid1.inset_locator import mark_inset
from pathlib import Path

plt.style.use("./paper-matplotlib-figs.mplstyle")
pt = 1.0 / 72.27  # point to inch
cmame_data = {
    "paperheight": 745.4622 * pt,
    "columnwidth": 468.3324 * pt,
}
INSET_COLOR = "coral"  # "#191970"
COLUMN_TITLE = {
    "ha": "center",
    "va": "center_baseline",
    "bbox": dict(
        facecolor="white",
        edgecolor="black",
        linewidth=0.5,
        boxstyle="square, pad=0.22",
    ),
}
STRUT = r"\rule[-0.3em]{0.01pt}{1.1em}"


def get_hatch_for_level_float(num: float):
    if num < -1.0e-12:
        return ""
    elif -1.0e-12 <= num < 1.0:
        return "-"
    elif 1.0 <= num < 10.0:
        return "/"
    elif 10.0 <= num:
        return "o"


def column_center(ax, cax=None):
    """Horizontal center of an axes (optionally including its colorbar) in figure coords."""
    p = ax.get_position()
    x0, x1 = p.x0, p.x1
    if cax is not None:
        x1 = cax.get_position().x1
    return 0.5 * (x0 + x1)


def plot_error_map(
    df,
    map_title,
    ax,
    num_xticks,
    num_yticks,
    inset_data=None,
    curve_data=None,
):
    grid = df.pivot(
        index="shear_increment",
        columns="tension_increment",
        values="relative_second_pk_stress_error",
    )

    X = grid.columns.to_numpy()  # N values
    Y = grid.index.to_numpy()  # M values
    Z = grid.to_numpy() * 100  # shape (M, N)

    # Determine spaced contour levels
    vmax = np.nanmax(Z)
    levels = np.array([-100.0, -1.0e-16])
    if vmax > 1:
        levels = np.concatenate((levels, [1.0]))
    if vmax > 10:
        levels = np.concatenate((levels, [10.0]))
    levels = np.concatenate((levels, [vmax]))

    colors = [0.45] + [1.0] * (len(levels) - 3)
    if levels[-1] > 10.0:
        colors += [0.8]
    else:
        colors += [1.0]
    colors = [str(c) for c in colors]
    contour = ax.contourf(
        X,
        Y,
        Z,
        levels=levels,
        hatches=[get_hatch_for_level_float(item) for item in levels],
        colors=colors,
        norm=Normalize(vmin=0, vmax=vmax),
    )
    ax.set_xlabel(r"tension increment $\Delta_{\mathrm{tension}}$")
    ax.set_ylabel(r"shear increment $\Delta_{\mathrm{shear}}$")
    ax.set_title(map_title)
    ax.set_xticks(
        np.linspace(min(X), max(X), num_xticks),
    )
    ax.set_yticks(
        np.linspace(min(Y), max(Y), num_yticks),
    )

    if inset_data:
        inset_grid = inset_data["df"].pivot(
            index="shear_increment",
            columns="tension_increment",
            values="relative_second_pk_stress_error",
        )

        inset_X = inset_grid.columns.to_numpy()  # N values
        inset_Y = inset_grid.index.to_numpy()  # M values
        inset_Z = inset_grid.to_numpy() * 100  # shape (M, N)

        axins = ax.inset_axes(
            inset_data["lbwh_positioning"],
        )

        # Plot the same data in the inset
        axins.contourf(
            inset_X,
            inset_Y,
            inset_Z,
            levels=levels,
            colors=colors,
            hatches=[get_hatch_for_level_float(item) for item in levels],
        )

        # Define zoom region
        axins.set_xlim(inset_data["xlim"])
        axins.set_ylim(inset_data["ylim"])

        # Optional: remove tick labels
        axins.set_xticks(
            inset_data["xlim"][1:]
        )  # we ignore the first item to draw 0 only once!
        axins.set_xticklabels(inset_data["xticklabels"][1:])
        axins.set_yticks(inset_data["ylim"])
        axins.set_yticklabels(inset_data["yticklabels"])

        # Add boxes around tick labels
        for label in axins.get_xticklabels() + axins.get_yticklabels():
            label.set_bbox(
                dict(
                    facecolor="white",
                    edgecolor=INSET_COLOR,
                    boxstyle="square,pad=0.2",
                    linewidth=0.8,
                )
            )

        patch, conn1, conn2 = mark_inset(
            ax, axins, loc1=2, loc2=4, fc="none", ec=INSET_COLOR, linestyle="solid"
        )

        # Must be lower than the inset's axis zorder (0.5 with axisbelow=True, 1.5 otherwise)
        for c in (conn1, conn2):
            c.set_zorder(axins.xaxis.get_zorder() - 0.1)

        # Axis labels and tick labels
        axins.xaxis.label.set_color(INSET_COLOR)
        axins.yaxis.label.set_color(INSET_COLOR)
        axins.tick_params(axis="both", colors=INSET_COLOR)

        # Tick marks and axis spines
        for spine in axins.spines.values():
            spine.set_color(INSET_COLOR)
            spine.set_linewidth(2)
        # Inset border
        axins.patch.set_edgecolor(INSET_COLOR)

    # curve
    if curve_data:
        x_curve = np.linspace(curve_data["xlim"][0], curve_data["xlim"][1], 100)
        y_curve = curve_data["ylim"][1] * np.sqrt(
            1 - (x_curve / curve_data["xlim"][1]) ** 2
        )
        ax.plot(x_curve, y_curve, color="red", linewidth=1.5, linestyle="dashed")

        # compute and output the ratio of evaluable "area" within the "area" delimited by the curve
        x_mask = (X >= curve_data["xlim"][0]) & (X <= curve_data["xlim"][1])
        X_restricted_by_curve = X[x_mask]
        Z_restricted_by_curve = Z[:, x_mask]
        Y_boundary = np.interp(X_restricted_by_curve, x_curve, y_curve)
        num_of_states_within_area = 0
        num_of_evaluable_states_within_area = 0
        for ix, x in enumerate(X_restricted_by_curve):
            for iy, y in enumerate(Y):
                if y < Y_boundary[ix]:
                    num_of_states_within_area += 1
                    z = Z_restricted_by_curve[iy, ix]
                    if z > 0:
                        num_of_evaluable_states_within_area += 1

        print(
            f"Ratio of evaluable area: {num_of_evaluable_states_within_area / num_of_states_within_area * 100:.2f}%"
        )

    return contour, levels


def plot_rate_column_three_subplots(data_dict, fig, ax, column_index):
    """Plots an entire column corresponding to a strain rate of the paper plots; this contains three rows / subplots (R-simulation, IC-simulation with same range as R, IC-simulation with its extended range)"""
    R_delimitation_curve_evaluability = None
    if "R_delimitation_curve_evaluability" in data_dict:
        R_delimitation_curve_evaluability = data_dict[
            "R_delimitation_curve_evaluability"
        ]

    (
        contour_R,
        levels_R,
    ) = plot_error_map(
        ax=ax[0, column_index],
        df=data_dict["R"]["df"],
        map_title=data_dict["R"]["map_title"],
        num_xticks=data_dict["R"]["num_xticks"],
        num_yticks=data_dict["R"]["num_yticks"],
        inset_data=None,
        curve_data=R_delimitation_curve_evaluability,
    )
    cbar = fig.colorbar(contour_R, ax=ax[0, column_index])
    cbar.set_ticklabels(
        ["non-eval."] + [f"{np.abs(item):.2f} \%" for item in levels_R[1:]]
    )

    (
        contour_IC_same_as_R,
        levels_IC_same_as_R,
    ) = plot_error_map(
        ax=ax[1, column_index],
        df=data_dict["IC_same_range_as_R"]["df"],
        map_title=data_dict["IC_same_range_as_R"]["map_title"],
        num_xticks=data_dict["IC_same_range_as_R"]["num_xticks"],
        num_yticks=data_dict["IC_same_range_as_R"]["num_yticks"],
        inset_data=None,
        curve_data=R_delimitation_curve_evaluability,
    )
    cbar = fig.colorbar(contour_IC_same_as_R, ax=ax[1, column_index])
    cbar.set_ticklabels(
        ["non-eval."] + [f"{np.abs(item):.2f} \%" for item in levels_IC_same_as_R[1:]]
    )

    (
        contour_IC,
        levels_IC,
    ) = plot_error_map(
        ax=ax[2, column_index],
        df=data_dict["IC"]["df"],
        map_title=data_dict["IC"]["map_title"],
        num_xticks=data_dict["IC"]["num_xticks"],
        num_yticks=data_dict["IC"]["num_yticks"],
        inset_data={**data_dict["IC_custom_range_inset"]}
        if "IC_custom_range_inset" in data_dict
        else {},
    )
    cbar = fig.colorbar(contour_IC, ax=ax[2, column_index])
    cbar.set_ticklabels(
        ["non-eval."] + [f"{np.abs(item):.2f} \%" for item in levels_IC[1:]]
    )


def plot_error_maps_paper():
    """Plots the error maps we will include into the paper, with two columns: high incrementation rate and low incrementation rate.
    Uses plot_rate_column_three_subplots, meaning that each column has 3 rows / subplots.
    """

    pdf_file = Path("./figures/error-maps-tension-only-yield-point-paper.pdf").resolve()
    fig, ax = plt.subplots(
        nrows=3,
        ncols=2,
        figsize=(cmame_data["columnwidth"], cmame_data["columnwidth"]),
    )

    # get starting point: increments $u_y$ and $u_z$ initializing plastic flow
    data_dict_high_incrementation_rate = {
        "R": {
            "df": pd.read_csv(
                "./viscoplastic-material-error-map-csv-files/viscoplastic-error-map-tension_only_yield_point_incrementation_rate_1e3_R.csv"
            ),
            "map_title": r"\textbf{Elastic predictor}",
            "num_xticks": 6,
            "num_yticks": 6,
        },
        "IC_same_range_as_R": {
            "df": pd.read_csv(
                "./viscoplastic-material-error-map-csv-files/viscoplastic-error-map-tension_only_yield_point_incrementation_rate_1e3_IC_same_range_as_R.csv"
            ),
            "map_title": r"\textbf{AEI: same range as elastic predictor}",
            "num_xticks": 6,
            "num_yticks": 6,
        },
        "IC": {
            "df": pd.read_csv(
                "./viscoplastic-material-error-map-csv-files/viscoplastic-error-map-tension_only_yield_point_incrementation_rate_1e3_IC.csv"
            ),
            "map_title": r"\textbf{AEI: extended range}",
            "num_xticks": 5,
            "num_yticks": 5,
        },
        "IC_custom_range_inset": {
            "df": pd.read_csv(
                "./viscoplastic-material-error-map-csv-files/viscoplastic-error-map-tension_only_yield_point_incrementation_rate_1e3_IC_custom_range.csv"
            ),
            "lbwh_positioning": [0.85, 0.2, 0.05, 0.75],
            "height": 0.8,
            "loc": "upper right",
            "xlim": (0.0, 0.01),
            "xticklabels": (0, 0.01),
            "ylim": (0.0, 1.00),
            "yticklabels": (0, 1.00),
        },
    }
    plot_rate_column_three_subplots(
        data_dict=data_dict_high_incrementation_rate,
        fig=fig,
        ax=ax,
        column_index=0,
    )

    data_dict_low_incrementation_rate = {
        "R": {
            "df": pd.read_csv(
                "./viscoplastic-material-error-map-csv-files/viscoplastic-error-map-tension_only_yield_point_incrementation_rate_1em3_R.csv"
            ),
            "map_title": r"\textbf{Elastic predictor}",
            "num_xticks": 6,
            "num_yticks": 6,
        },
        "IC_same_range_as_R": {
            "df": pd.read_csv(
                "./viscoplastic-material-error-map-csv-files/viscoplastic-error-map-tension_only_yield_point_incrementation_rate_1em3_IC_same_range_as_R.csv"
            ),
            "map_title": r"\textbf{AEI: same range as elastic predictor}",
            "num_xticks": 6,
            "num_yticks": 6,
        },
        "IC": {
            "df": pd.read_csv(
                "./viscoplastic-material-error-map-csv-files/viscoplastic-error-map-tension_only_yield_point_incrementation_rate_1em3_IC.csv"
            ),
            "map_title": r"\textbf{AEI: extended range}",
            "num_xticks": 6,
            "num_yticks": 6,
        },
        "IC_custom_range_inset": {
            "df": pd.read_csv(
                "./viscoplastic-material-error-map-csv-files/viscoplastic-error-map-tension_only_yield_point_incrementation_rate_1em3_IC_custom_range.csv"
            ),
            "lbwh_positioning": [0.85, 0.2, 0.05, 0.75],
            "height": 0.8,
            "loc": "upper right",
            "xlim": (0.0, 0.005),
            "xticklabels": (0, 0.005),
            "ylim": (0.0, 0.02),
            "yticklabels": (0, 0.02),
        },
        "R_delimitation_curve_evaluability": {
            "xlim": [0.0, 0.0017],
            "ylim": [0.0, 0.0050],
        },
    }
    plot_rate_column_three_subplots(
        data_dict=data_dict_low_incrementation_rate,
        fig=fig,
        ax=ax,
        column_index=1,
    )

    plt.tight_layout()
    plt.subplots_adjust(top=0.9, hspace=0.5, wspace=0.5)
    fig.canvas.draw()
    ax_column_center_x = column_center(ax[0, 0])
    ax_height_y = ax[0, 0].get_position().y1
    fig.text(
        ax_column_center_x,
        ax_height_y + 0.075,
        STRUT
        + r"\textbf{High incrementation rate}: $\dot{\Delta} = 1000\ \mathrm{s}^{-1}$",
        **COLUMN_TITLE,
    )
    ax_column_center_x = column_center(ax[0, 1])
    ax_height_y = ax[0, 1].get_position().y1
    fig.text(
        ax_column_center_x,
        ax_height_y + 0.075,
        STRUT
        + r"\textbf{Low incrementation rate}: $\dot{\Delta} = 0.001\ \mathrm{s}^{-1}$",
        **COLUMN_TITLE,
    )

    plt.savefig(
        str(pdf_file),
    )
    print(f"Successfully plotted to {pdf_file}")


def plot_error_maps_tension_only_yield_point():
    """Plots the error maps for the tension-only yield surface point, with three columns: high, mid and low incrementation rates.
    Uses plot_rate_column_three_subplots, meaning that each column has 3 rows / subplots.
    """

    pdf_file = Path("./figures/error-maps-tension-only-yield-point.pdf").resolve()
    fig, ax = plt.subplots(
        nrows=3,
        ncols=3,
        figsize=(cmame_data["columnwidth"] * 1.3, cmame_data["columnwidth"] * 1.3),
    )

    # get starting point: increments
    data_dict_high_incrementation_rate = {
        "R": {
            "df": pd.read_csv(
                "./viscoplastic-material-error-map-csv-files/viscoplastic-error-map-tension_only_yield_point_incrementation_rate_1e3_R.csv"
            ),
            "map_title": r"\textbf{Elastic predictor}",
            "num_xticks": 6,
            "num_yticks": 6,
        },
        "IC_same_range_as_R": {
            "df": pd.read_csv(
                "./viscoplastic-material-error-map-csv-files/viscoplastic-error-map-tension_only_yield_point_incrementation_rate_1e3_IC_same_range_as_R.csv"
            ),
            "map_title": r"\textbf{AEI: same range as elastic predictor}",
            "num_xticks": 6,
            "num_yticks": 6,
        },
        "IC": {
            "df": pd.read_csv(
                "./viscoplastic-material-error-map-csv-files/viscoplastic-error-map-tension_only_yield_point_incrementation_rate_1e3_IC.csv"
            ),
            "map_title": r"\textbf{AEI: extended range}",
            "num_xticks": 5,
            "num_yticks": 5,
        },
        "IC_custom_range_inset": {
            "df": pd.read_csv(
                "./viscoplastic-material-error-map-csv-files/viscoplastic-error-map-tension_only_yield_point_incrementation_rate_1e3_IC_custom_range.csv"
            ),
            "lbwh_positioning": [0.85, 0.2, 0.05, 0.75],
            "height": 0.8,
            "loc": "upper right",
            "xlim": (0.0, 0.008),
            "xticklabels": (0, 0.008),
            "ylim": (0.0, 10.00),
            "yticklabels": (0, 10.00),
        },
    }
    plot_rate_column_three_subplots(
        data_dict=data_dict_high_incrementation_rate,
        fig=fig,
        ax=ax,
        column_index=0,
    )
    fig.text(
        0.334 / 2.0,
        0.95,
        r"High incrementation rate: $\dot{\Delta} = 1000\ \mathrm{s}^{-1}$",
        **COLUMN_TITLE,
    )

    data_dict_mid_incrementation_rate = {
        "R": {
            "df": pd.read_csv(
                "./viscoplastic-material-error-map-csv-files/viscoplastic-error-map-tension_only_yield_point_incrementation_rate_1_R.csv"
            ),
            "map_title": r"\textbf{Elastic predictor}",
            "num_xticks": 6,
            "num_yticks": 6,
        },
        "IC_same_range_as_R": {
            "df": pd.read_csv(
                "./viscoplastic-material-error-map-csv-files/viscoplastic-error-map-tension_only_yield_point_incrementation_rate_1_IC_same_range_as_R.csv"
            ),
            "map_title": r"\textbf{AEI: same range as elastic predictor}",
            "num_xticks": 6,
            "num_yticks": 6,
        },
        "IC": {
            "df": pd.read_csv(
                "./viscoplastic-material-error-map-csv-files/viscoplastic-error-map-tension_only_yield_point_incrementation_rate_1_IC.csv"
            ),
            "map_title": r"\textbf{AEI: extended range}",
            "num_xticks": 5,
            "num_yticks": 5,
        },
        "IC_custom_range_inset": {
            "df": pd.read_csv(
                "./viscoplastic-material-error-map-csv-files/viscoplastic-error-map-tension_only_yield_point_incrementation_rate_1_IC_custom_range.csv"
            ),
            "lbwh_positioning": [0.85, 0.2, 0.05, 0.75],
            "height": 0.8,
            "loc": "upper right",
            "xlim": (0.0, 0.008),
            "xticklabels": (0, 0.008),
            "ylim": (0.0, 10.00),
            "yticklabels": (0, 10.00),
        },
    }
    plot_rate_column_three_subplots(
        data_dict=data_dict_mid_incrementation_rate,
        fig=fig,
        ax=ax,
        column_index=1,
    )
    fig.text(
        0.5,
        0.95,
        r"Mid incrementation rate: $\dot{\Delta} = 1\ \mathrm{s}^{-1}$",
        **COLUMN_TITLE,
    )

    data_dict_low_incrementation_rate = {
        "R": {
            "df": pd.read_csv(
                "./viscoplastic-material-error-map-csv-files/viscoplastic-error-map-tension_only_yield_point_incrementation_rate_1em3_R.csv"
            ),
            "map_title": r"\textbf{Elastic predictor}",
            "num_xticks": 6,
            "num_yticks": 6,
        },
        "IC_same_range_as_R": {
            "df": pd.read_csv(
                "./viscoplastic-material-error-map-csv-files/viscoplastic-error-map-tension_only_yield_point_incrementation_rate_1em3_IC_same_range_as_R.csv"
            ),
            "map_title": r"\textbf{AEI: same range as elastic predictor}",
            "num_xticks": 6,
            "num_yticks": 6,
        },
        "IC": {
            "df": pd.read_csv(
                "./viscoplastic-material-error-map-csv-files/viscoplastic-error-map-tension_only_yield_point_incrementation_rate_1em3_IC.csv"
            ),
            "map_title": r"\textbf{AEI: extended range}",
            "num_xticks": 6,
            "num_yticks": 6,
        },
        "IC_custom_range_inset": {
            "df": pd.read_csv(
                "./viscoplastic-material-error-map-csv-files/viscoplastic-error-map-tension_only_yield_point_incrementation_rate_1em3_IC_custom_range.csv"
            ),
            "lbwh_positioning": [0.85, 0.2, 0.05, 0.75],
            "height": 0.8,
            "loc": "upper right",
            "xlim": (0.0, 0.005),
            "xticklabels": (0, 0.005),
            "ylim": (0.0, 0.02),
            "yticklabels": (0, 0.02),
        },
        "R_delimitation_curve_evaluability": {
            "xlim": [0.0, 0.0017],
            "ylim": [0.0, 0.005],
        },
    }
    plot_rate_column_three_subplots(
        data_dict=data_dict_low_incrementation_rate,
        fig=fig,
        ax=ax,
        column_index=2,
    )
    fig.text(
        1.667 / 2.0,
        0.95,
        r"Low incrementation rate: $\dot{\Delta} = 0.001\ \mathrm{s}^{-1}$",
        **COLUMN_TITLE,
    )

    # plt.tight_layout()
    plt.subplots_adjust(top=0.9, hspace=0.5, wspace=0.5)
    plt.savefig(
        str(pdf_file),
    )
    print(f"Successfully plotted to {pdf_file}")


def plot_error_maps_shear_only_yield_point():
    """Plots the error maps for the shear-only yield surface point, with three columns: high, mid and low incrementation rates.
    Uses plot_rate_column_three_subplots, meaning that each column has 3 rows / subplots.
    """

    pdf_file = Path("./figures/error-maps-shear-only-yield-point.pdf").resolve()
    fig, ax = plt.subplots(
        nrows=3,
        ncols=3,
        figsize=(cmame_data["columnwidth"] * 1.3, cmame_data["columnwidth"] * 1.3),
    )

    # get starting point: increments
    data_dict_high_incrementation_rate = {
        "R": {
            "df": pd.read_csv(
                "./viscoplastic-material-error-map-csv-files/viscoplastic-error-map-shear_only_yield_point_incrementation_rate_1e3_R.csv"
            ),
            "map_title": r"\textbf{Elastic predictor}",
            "num_xticks": 6,
            "num_yticks": 6,
        },
        "IC_same_range_as_R": {
            "df": pd.read_csv(
                "./viscoplastic-material-error-map-csv-files/viscoplastic-error-map-shear_only_yield_point_incrementation_rate_1e3_IC_same_range_as_R.csv"
            ),
            "map_title": r"\textbf{AEI: same range as elastic predictor}",
            "num_xticks": 6,
            "num_yticks": 6,
        },
        "IC": {
            "df": pd.read_csv(
                "./viscoplastic-material-error-map-csv-files/viscoplastic-error-map-shear_only_yield_point_incrementation_rate_1e3_IC.csv"
            ),
            "map_title": r"\textbf{AEI: extended range}",
            "num_xticks": 5,
            "num_yticks": 5,
        },
        "IC_custom_range_inset": {
            "df": pd.read_csv(
                "./viscoplastic-material-error-map-csv-files/viscoplastic-error-map-shear_only_yield_point_incrementation_rate_1e3_IC_custom_range.csv"
            ),
            "lbwh_positioning": [0.85, 0.2, 0.05, 0.75],
            "height": 0.8,
            "loc": "upper right",
            "xlim": (0.0, 0.008),
            "xticklabels": (0, 0.008),
            "ylim": (0.0, 10.00),
            "yticklabels": (0, 10.00),
        },
    }
    plot_rate_column_three_subplots(
        data_dict=data_dict_high_incrementation_rate,
        fig=fig,
        ax=ax,
        column_index=0,
    )
    fig.text(
        0.334 / 2.0,
        0.95,
        r"High incrementation rate: $\dot{\Delta} = 1000\ \mathrm{s}^{-1}$",
        **COLUMN_TITLE,
    )

    data_dict_mid_incrementation_rate = {
        "R": {
            "df": pd.read_csv(
                "./viscoplastic-material-error-map-csv-files/viscoplastic-error-map-shear_only_yield_point_incrementation_rate_1_R.csv"
            ),
            "map_title": r"\textbf{Elastic predictor}",
            "num_xticks": 6,
            "num_yticks": 6,
        },
        "IC_same_range_as_R": {
            "df": pd.read_csv(
                "./viscoplastic-material-error-map-csv-files/viscoplastic-error-map-shear_only_yield_point_incrementation_rate_1_IC_same_range_as_R.csv"
            ),
            "map_title": r"\textbf{AEI: same range as elastic predictor}",
            "num_xticks": 6,
            "num_yticks": 6,
        },
        "IC": {
            "df": pd.read_csv(
                "./viscoplastic-material-error-map-csv-files/viscoplastic-error-map-shear_only_yield_point_incrementation_rate_1_IC.csv"
            ),
            "map_title": r"\textbf{AEI: extended range}",
            "num_xticks": 5,
            "num_yticks": 5,
        },
        "IC_custom_range_inset": {
            "df": pd.read_csv(
                "./viscoplastic-material-error-map-csv-files/viscoplastic-error-map-shear_only_yield_point_incrementation_rate_1_IC_custom_range.csv"
            ),
            "lbwh_positioning": [0.85, 0.2, 0.05, 0.75],
            "height": 0.8,
            "loc": "upper right",
            "xlim": (0.0, 0.008),
            "xticklabels": (0, 0.008),
            "ylim": (0.0, 10.00),
            "yticklabels": (0, 10.00),
        },
    }
    plot_rate_column_three_subplots(
        data_dict=data_dict_mid_incrementation_rate,
        fig=fig,
        ax=ax,
        column_index=1,
    )
    fig.text(
        0.5,
        0.95,
        r"Mid incrementation rate: $\dot{\Delta} = 1\ \mathrm{s}^{-1}$",
        **COLUMN_TITLE,
    )

    data_dict_low_incrementation_rate = {
        "R": {
            "df": pd.read_csv(
                "./viscoplastic-material-error-map-csv-files/viscoplastic-error-map-shear_only_yield_point_incrementation_rate_1em3_R.csv"
            ),
            "map_title": r"\textbf{Elastic predictor}",
            "num_xticks": 6,
            "num_yticks": 6,
        },
        "IC_same_range_as_R": {
            "df": pd.read_csv(
                "./viscoplastic-material-error-map-csv-files/viscoplastic-error-map-shear_only_yield_point_incrementation_rate_1em3_IC_same_range_as_R.csv"
            ),
            "map_title": r"\textbf{AEI: same range as elastic predictor}",
            "num_xticks": 6,
            "num_yticks": 6,
        },
        "IC": {
            "df": pd.read_csv(
                "./viscoplastic-material-error-map-csv-files/viscoplastic-error-map-shear_only_yield_point_incrementation_rate_1em3_IC.csv"
            ),
            "map_title": r"\textbf{AEI: extended range}",
            "num_xticks": 6,
            "num_yticks": 6,
        },
        "IC_custom_range_inset": {
            "df": pd.read_csv(
                "./viscoplastic-material-error-map-csv-files/viscoplastic-error-map-shear_only_yield_point_incrementation_rate_1em3_IC_custom_range.csv"
            ),
            "lbwh_positioning": [0.85, 0.2, 0.05, 0.75],
            "height": 0.8,
            "loc": "upper right",
            "xlim": (0.0, 0.005),
            "xticklabels": (0, 0.005),
            "ylim": (0.0, 0.02),
            "yticklabels": (0, 0.02),
        },
    }
    plot_rate_column_three_subplots(
        data_dict=data_dict_low_incrementation_rate,
        fig=fig,
        ax=ax,
        column_index=2,
    )
    fig.text(
        1.667 / 2.0,
        0.95,
        r"Low incrementation rate: $\dot{\Delta} = 0.001\ \mathrm{s}^{-1}$",
        **COLUMN_TITLE,
    )

    # plt.tight_layout()
    plt.subplots_adjust(top=0.9, hspace=0.5, wspace=0.5)
    plt.savefig(
        str(pdf_file),
    )
    print(f"Successfully plotted to {pdf_file}")


def plot_error_maps_tension_shear_yield_point():
    """Plots the error maps for the shear-only yield surface point, with three columns: high, mid and low incrementation rates.
    Uses plot_rate_column_three_subplots, meaning that each column has 3 rows / subplots.
    """

    pdf_file = Path("./figures/error-maps-tension-shear-yield-point.pdf").resolve()
    fig, ax = plt.subplots(
        nrows=3,
        ncols=3,
        figsize=(cmame_data["columnwidth"] * 1.3, cmame_data["columnwidth"] * 1.3),
    )

    # get starting point: increments
    data_dict_high_incrementation_rate = {
        "R": {
            "df": pd.read_csv(
                "./viscoplastic-material-error-map-csv-files/viscoplastic-error-map-tension_shear_yield_point_incrementation_rate_1e3_R.csv"
            ),
            "map_title": r"\textbf{Elastic predictor}",
            "num_xticks": 6,
            "num_yticks": 6,
        },
        "IC_same_range_as_R": {
            "df": pd.read_csv(
                "./viscoplastic-material-error-map-csv-files/viscoplastic-error-map-tension_shear_yield_point_incrementation_rate_1e3_IC_same_range_as_R.csv"
            ),
            "map_title": r"\textbf{AEI: same range as elastic predictor}",
            "num_xticks": 6,
            "num_yticks": 6,
        },
        "IC": {
            "df": pd.read_csv(
                "./viscoplastic-material-error-map-csv-files/viscoplastic-error-map-tension_shear_yield_point_incrementation_rate_1e3_IC.csv"
            ),
            "map_title": r"\textbf{AEI: extended range}",
            "num_xticks": 5,
            "num_yticks": 5,
        },
        "IC_custom_range_inset": {
            "df": pd.read_csv(
                "./viscoplastic-material-error-map-csv-files/viscoplastic-error-map-tension_shear_yield_point_incrementation_rate_1e3_IC_custom_range.csv"
            ),
            "lbwh_positioning": [0.85, 0.2, 0.05, 0.75],
            "height": 0.8,
            "loc": "upper right",
            "xlim": (0.0, 0.008),
            "xticklabels": (0, 0.008),
            "ylim": (0.0, 10.00),
            "yticklabels": (0, 10.00),
        },
    }
    plot_rate_column_three_subplots(
        data_dict=data_dict_high_incrementation_rate,
        fig=fig,
        ax=ax,
        column_index=0,
    )
    fig.text(
        0.334 / 2.0,
        0.95,
        r"High incrementation rate: $\dot{\Delta} = 1000\ \mathrm{s}^{-1}$",
        **COLUMN_TITLE,
    )

    data_dict_mid_incrementation_rate = {
        "R": {
            "df": pd.read_csv(
                "./viscoplastic-material-error-map-csv-files/viscoplastic-error-map-tension_shear_yield_point_incrementation_rate_1_R.csv"
            ),
            "map_title": r"\textbf{Elastic predictor}",
            "num_xticks": 6,
            "num_yticks": 6,
        },
        "IC_same_range_as_R": {
            "df": pd.read_csv(
                "./viscoplastic-material-error-map-csv-files/viscoplastic-error-map-tension_shear_yield_point_incrementation_rate_1_IC_same_range_as_R.csv"
            ),
            "map_title": r"\textbf{AEI: same range as elastic predictor}",
            "num_xticks": 6,
            "num_yticks": 6,
        },
        "IC": {
            "df": pd.read_csv(
                "./viscoplastic-material-error-map-csv-files/viscoplastic-error-map-tension_shear_yield_point_incrementation_rate_1_IC.csv"
            ),
            "map_title": r"\textbf{AEI: extended range}",
            "num_xticks": 5,
            "num_yticks": 5,
        },
        "IC_custom_range_inset": {
            "df": pd.read_csv(
                "./viscoplastic-material-error-map-csv-files/viscoplastic-error-map-tension_shear_yield_point_incrementation_rate_1_IC_custom_range.csv"
            ),
            "lbwh_positioning": [0.85, 0.2, 0.05, 0.75],
            "height": 0.8,
            "loc": "upper right",
            "xlim": (0.0, 0.008),
            "xticklabels": (0, 0.008),
            "ylim": (0.0, 10.00),
            "yticklabels": (0, 10.00),
        },
    }
    plot_rate_column_three_subplots(
        data_dict=data_dict_mid_incrementation_rate,
        fig=fig,
        ax=ax,
        column_index=1,
    )
    fig.text(
        0.5,
        0.95,
        r"Mid incrementation rate: $\dot{\Delta} = 1\ \mathrm{s}^{-1}$",
        **COLUMN_TITLE,
    )

    data_dict_low_incrementation_rate = {
        "R": {
            "df": pd.read_csv(
                "./viscoplastic-material-error-map-csv-files/viscoplastic-error-map-tension_shear_yield_point_incrementation_rate_1em3_R.csv"
            ),
            "map_title": r"\textbf{Elastic predictor}",
            "num_xticks": 6,
            "num_yticks": 6,
        },
        "IC_same_range_as_R": {
            "df": pd.read_csv(
                "./viscoplastic-material-error-map-csv-files/viscoplastic-error-map-tension_shear_yield_point_incrementation_rate_1em3_IC_same_range_as_R.csv"
            ),
            "map_title": r"\textbf{AEI: same range as elastic predictor}",
            "num_xticks": 6,
            "num_yticks": 6,
        },
        "IC": {
            "df": pd.read_csv(
                "./viscoplastic-material-error-map-csv-files/viscoplastic-error-map-tension_shear_yield_point_incrementation_rate_1em3_IC.csv"
            ),
            "map_title": r"\textbf{AEI: extended range}",
            "num_xticks": 6,
            "num_yticks": 6,
        },
        "IC_custom_range_inset": {
            "df": pd.read_csv(
                "./viscoplastic-material-error-map-csv-files/viscoplastic-error-map-tension_shear_yield_point_incrementation_rate_1em3_IC_custom_range.csv"
            ),
            "lbwh_positioning": [0.85, 0.2, 0.05, 0.75],
            "height": 0.8,
            "loc": "upper right",
            "xlim": (0.0, 0.005),
            "xticklabels": (0, 0.005),
            "ylim": (0.0, 0.02),
            "yticklabels": (0, 0.02),
        },
    }
    plot_rate_column_three_subplots(
        data_dict=data_dict_low_incrementation_rate,
        fig=fig,
        ax=ax,
        column_index=2,
    )
    fig.text(
        1.667 / 2.0,
        0.95,
        r"Low incrementation rate: $\dot{\Delta} = 0.001\ \mathrm{s}^{-1}$",
        **COLUMN_TITLE,
    )

    # plt.tight_layout()
    plt.subplots_adjust(top=0.9, hspace=0.5, wspace=0.5)
    plt.savefig(
        str(pdf_file),
    )
    print(f"Successfully plotted to {pdf_file}")


if __name__ == "__main__":
    plot_error_maps_paper()
    # plot_error_maps_tension_only_yield_point()
    # plot_error_maps_shear_only_yield_point()
    # plot_error_maps_tension_shear_yield_point()
