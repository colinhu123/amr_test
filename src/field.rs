use crate::constant;
use crate::pr;
use crate::pr::CellPosition;
use crate::reconstruction;
use crate::state;

pub struct GridInfo {
    pub x0: f64,
    pub dx: f64,
    pub nx: usize,
}

impl GridInfo {
    pub fn new(x0: f64, dx: f64, nx: usize) -> Self {
        Self { x0, dx, nx }
    }
}

pub struct Level {
    pub level: usize,
    pub grid_info: GridInfo,
    pub value: Vec<state::State>,
    pub state: Vec<state::CellSate>,
}

impl Level {
    pub fn new(l: usize, grid_info: GridInfo) -> Self {
        let nx = grid_info.nx;
        Self {
            level: l,
            grid_info,
            value: vec![state::State::new(); nx],
            state: vec![state::CellSate::EMPTY; nx],
        }
    }

    pub fn len(&self) -> usize {
        self.value.len()
    }
}

pub struct Field {
    pub grid_info: GridInfo,
    pub r: usize,
    pub levels: Vec<Level>,
}

impl Field {
    pub fn new(max_depth: usize, grid_info: GridInfo, r: usize) -> Self {
        let mut levels: Vec<Level> = vec![];
        let nx = grid_info.nx;
        let dx = grid_info.dx;
        let x0 = grid_info.x0;
        for i in 0..max_depth {
            let local_nx = nx * ((r as f64).powi(i as i32) as usize);
            let local_dx = dx / ((r as f64).powi(i as i32) as f64);
            let local_grid_info = GridInfo::new(x0, local_dx, local_nx);
            levels.push(Level::new(i, local_grid_info));
        }

        Self {
            grid_info,
            r,
            levels,
        }
    }

    pub fn get(&self, l: usize, idx: isize) -> state::State {
        let level = &self.levels[l];

        let idx = idx.rem_euclid(level.len() as isize) as usize;

        if level.state[idx] == state::CellSate::EMPTY {
            panic!("trying to fetch value from undefined cell")
        } else {
            return level.value[idx];
        }
    }

    pub fn get_state(&self, l: usize, idx: isize) -> state::CellSate {
        let level = &self.levels[l];

        let idx = idx.rem_euclid(level.len() as isize) as usize;

        if level.state[idx] == state::CellSate::EMPTY {
            panic!("trying to fetch value from undefined cell")
        } else {
            return level.state[idx];
        }
    }

    pub fn prolongation_point(&self, l: usize, idx: usize) -> state::State {
        let fine_level = &self.levels[l];
        let idx = idx % fine_level.len();
        let center = ((idx as f64) / (self.r as f64)).floor() as isize;
        let mut position = pr::CellPosition::LEFT;
        if idx % self.r == 0 {
            position = pr::CellPosition::LEFT;
        } else {
            position = pr::CellPosition::RIGHT;
        }

        let stencil = [
            self.get(l - 1, center - 2),
            self.get(l - 1, center - 1),
            self.get(l - 1, center),
            self.get(l - 1, center + 1),
            self.get(l - 1, center + 2),
        ];

        prolongation_1d(stencil, position)
    }

    pub fn restriction_point(&self, l: usize, idx: usize) -> state::State {
        let coarse_level = &self.levels[l];
        let idx = idx % coarse_level.len();
        let center = (self.r * idx) as isize;
        let stencil = [
            self.get(l + 1, center - 2),
            self.get(l + 1, center - 1),
            self.get(l + 1, center),
            self.get(l + 1, center + 1),
            self.get(l + 1, center + 2),
            self.get(l + 1, center + 3),
        ];
        return restriction_1d(stencil);
    }

    fn label_ghost(&mut self) {
        // Start from level 1, excluding the coarsest level
        for l in 1..self.levels.len() {
            // Clone original topology
            let original_state = self.levels[l].state.clone();
            let n = original_state.len();

            if n == 0 {
                continue;
            }

            // Record ghost indices
            let mut ghost_mask = vec![false; n];

            for i in 0..n {
                let j = (i + 1) % n;

                // Left boundary: EMPTY | ACTIVE
                if original_state[i] == state::CellSate::EMPTY
                    && original_state[j] == state::CellSate::ACTIVE
                {
                    ghost_mask[(i + n - (2 % n)) % n] = true;
                    ghost_mask[(i + n - (1 % n)) % n] = true;
                    ghost_mask[i] = true;
                }
                // Right boundary: ACTIVE | EMPTY
                else if original_state[i] == state::CellSate::ACTIVE
                    && original_state[j] == state::CellSate::EMPTY
                {
                    ghost_mask[(i + 1) % n] = true;
                    ghost_mask[(i + 2) % n] = true;
                    ghost_mask[(i + 3) % n] = true;
                }
            }

            // Only EMPTY cells can become GHOST
            for idx in 0..n {
                if ghost_mask[idx] && original_state[idx] == state::CellSate::EMPTY {
                    self.levels[l].state[idx] = state::CellSate::GHOST;
                }
            }
        }
    }

    fn label_covered(&mut self) {
        for l in 0..(self.levels.len() - 1) {
            let k = l + 1;
            for idx in 0..self.levels[l].len() {
                if self.levels[k].state[self.r * idx] == state::CellSate::ACTIVE
                    || self.levels[k].state[self.r * idx] == state::CellSate::COVERED
                {
                    self.levels[l].state[idx] = state::CellSate::COVERED
                }
            }
        }
    }

    fn ghost_prolongation(&mut self) {
        for l in 1..self.levels.len() {
            let k = self.levels.len() - l;
            for idx in 0..self.levels[k].len() {
                if self.levels[k].state[idx] == state::CellSate::GHOST {
                    self.levels[k].value[idx] = self.prolongation_point(k, idx);
                }
            }
        }
    }

    fn covered_restriction(&mut self) {
        for l in 1..self.levels.len() {
            let k = self.levels.len() - l - 1;
            for idx in 0..self.levels[k].len() {
                if self.levels[k].state[idx] == state::CellSate::COVERED {
                    self.levels[k].value[idx] = self.restriction_point(k, idx);
                }
            }
        }
    }

    pub fn sync_state(&mut self) {
        self.ghost_prolongation();
        self.covered_restriction();
    }
    /*
    the face indicates the right face of the given index of cell
     */
    pub fn flux_reconstruction(&self, l: usize, idx: isize) -> state::Flux {
        let level = &self.levels[l];
        let center = idx.rem_euclid(level.len() as isize) as usize;
        // Interfaces used by evolved cells may have a GHOST cell on either
        // side. A GHOST value is valid after prolongation; only an EMPTY
        // target (an interface outside any active/ghost stencil) is invalid.
        if level.state[center] == state::CellSate::EMPTY {
            return state::Flux::zero();
        }

        let stencil = reconstruction::Stencil6::new([
            self.get(l, idx - 2),
            self.get(l, idx - 1),
            self.get(l, idx),
            self.get(l, idx + 1),
            self.get(l, idx + 2),
            self.get(l, idx + 3),
        ]);

        let u = stencil.reconstruction(constant::A);
        state::Flux::new_from_f64(u)
    }

    pub fn debug_plot(&self, filename: &str) -> std::io::Result<()> {
        use std::fmt::Write as FmtWrite;

        let width = 1400.0;
        let margin_left = 120.0;
        let margin_right = 30.0;
        let margin_top = 40.0;
        let row_height = 90.0;
        let cell_height = 42.0;

        let plot_width = width - margin_left - margin_right;

        let height = margin_top + row_height * self.levels.len() as f64 + 40.0;

        let x0 = self.grid_info.x0;

        let domain_length = self.grid_info.dx * self.grid_info.nx as f64;

        if domain_length <= 0.0 || !domain_length.is_finite() {
            return Err(std::io::Error::new(
                std::io::ErrorKind::InvalidInput,
                "Invalid grid domain",
            ));
        }

        let mut svg = String::new();

        // SVG header
        write!(
            svg,
            r##"<svg xmlns="http://www.w3.org/2000/svg"
        width="{width}" height="{height}"
        viewBox="0 0 {width} {height}">"##
        )
        .unwrap();

        // Background
        svg.push_str(r##"<rect width="100%" height="100%" fill="#ffffff"/>"##);

        // Title
        write!(
            svg,
            r##"<text x="20" y="25" font-size="18"
        font-weight="bold" fill="#222">
        AMR Grid Debug View
        </text>"##
        )
        .unwrap();

        // ==========================================
        // Draw each AMR level
        // ==========================================

        for (l, level) in self.levels.iter().enumerate() {
            let y = margin_top + l as f64 * row_height;

            // Level label
            write!(
                svg,
                r##"<text x="15" y="{}"
            font-size="15" font-weight="bold"
            fill="#222">Level {}</text>"##,
                y + 25.0,
                l
            )
            .unwrap();

            // Grid information
            write!(
                svg,
                r##"<text x="15" y="{}"
            font-size="10" fill="#666">
            dx={:.4}, nx={}
            </text>"##,
                y + 42.0,
                level.grid_info.dx,
                level.len()
            )
            .unwrap();

            // ==========================================
            // Draw each cell
            // ==========================================

            for idx in 0..level.len() {
                let cell = &level.value[idx];
                let cell_state = &level.state[idx];

                // Cell physical coordinates
                let cell_x = level.grid_info.x0 + idx as f64 * level.grid_info.dx;

                let px = margin_left + (cell_x - x0) / domain_length * plot_width;

                let cell_width = level.grid_info.dx / domain_length * plot_width;

                let py = y + 5.0;

                // State-dependent color
                let (label, color) = match cell_state {
                    state::CellSate::ACTIVE => ("A", "#BBE7CB"),

                    state::CellSate::EMPTY => ("E", "#E5E7EB"),

                    state::CellSate::GHOST => ("G", "#B9D9F5"),

                    state::CellSate::COVERED => ("C", "#F8D99B"),
                };

                // Cell rectangle and hover information
                write!(
                    svg,
                    r##"<g>
                <title>
                Level: {}
                Index: {}
                State: {}
                Value: {:.12e}
                </title>
                <rect x="{:.3}" y="{:.3}"
                width="{:.3}" height="{:.3}"
                fill="{}" stroke="#555"
                stroke-width="0.7"/>
                </g>"##,
                    l, idx, label, cell.u, px, py, cell_width, cell_height, color
                )
                .unwrap();

                // Display state and value
                // when enough space is available
                if cell_width >= 55.0 {
                    write!(
                        svg,
                        r##"<text x="{:.3}" y="{:.3}"
                    font-size="11"
                    font-weight="bold"
                    text-anchor="middle"
                    pointer-events="none"
                    fill="#222">{}</text>

                    <text x="{:.3}" y="{:.3}"
                    font-size="9"
                    text-anchor="middle"
                    pointer-events="none"
                    fill="#333">{:.3e}</text>"##,
                        px + cell_width / 2.0,
                        py + 15.0,
                        label,
                        px + cell_width / 2.0,
                        py + 31.0,
                        cell.u
                    )
                    .unwrap();
                } else if cell_width >= 18.0 {
                    // Only display state for smaller cells
                    write!(
                        svg,
                        r##"<text x="{:.3}" y="{:.3}"
                    font-size="10"
                    font-weight="bold"
                    text-anchor="middle"
                    pointer-events="none"
                    fill="#222">{}</text>"##,
                        px + cell_width / 2.0,
                        py + 26.0,
                        label
                    )
                    .unwrap();
                }
            }
        }

        // ==========================================
        // Draw legend
        // ==========================================

        let legend_y = height - 20.0;

        let legend = [
            ("ACTIVE", "#BBE7CB"),
            ("EMPTY", "#E5E7EB"),
            ("GHOST", "#B9D9F5"),
            ("COVERED", "#F8D99B"),
        ];

        for (i, (name, color)) in legend.iter().enumerate() {
            let x = margin_left + i as f64 * 130.0;

            write!(
                svg,
                r##"<rect x="{}" y="{}"
            width="12" height="12"
            fill="{}" stroke="#555"/>

            <text x="{}" y="{}"
            font-size="11" fill="#222">{}</text>"##,
                x,
                legend_y - 10.0,
                color,
                x + 17.0,
                legend_y,
                name
            )
            .unwrap();
        }

        // Close SVG
        svg.push_str("</svg>");

        // Write SVG to file
        std::fs::write(filename, svg)
    }

    pub fn label_state(&mut self) {
        self.label_covered();
        self.label_ghost();
    }
}

fn stencil2list(stencil: Vec<state::State>) -> Vec<f64> {
    let length = stencil.len();
    let mut target = vec![];

    for i in 0..length {
        target.push(stencil[i].u);
    }
    target
}

fn restriction_1d(stencil: [state::State; 6]) -> state::State {
    let stencil_tmp: [f64; 6] = std::array::from_fn(|i| stencil[i].u);
    let conservative = pr::weno5_symmetric_integral01(stencil_tmp);
    let left = stencil_tmp.iter().copied().fold(f64::INFINITY, f64::min);
    let right = stencil_tmp
        .iter()
        .copied()
        .fold(f64::NEG_INFINITY, f64::max);
    let du = right - left;
    let left = left - 0.5 * du;
    let right = right + 0.5 * du;
    let known = [
        stencil_tmp[0],
        stencil_tmp[1],
        stencil_tmp[4],
        stencil_tmp[5],
    ];
    let value = pr::solve_u_half_bisection(known, conservative, left, right);
    state::State::from_f64(value)
}

fn prolongation_1d(stencil: [state::State; 5], position: pr::CellPosition) -> state::State {
    let mut tmp: [f64; 5] = std::array::from_fn(|i| stencil[i].u);

    if position == pr::CellPosition::LEFT {
        tmp.reverse();
    }

    let conservative = pr::weno5_integral_half(tmp);

    let min_u = tmp.iter().copied().fold(f64::INFINITY, f64::min);
    let max_u = tmp.iter().copied().fold(f64::NEG_INFINITY, f64::max);

    let du = max_u - min_u;

    let left = min_u - 0.5 * du;
    let right = max_u + 0.5 * du;

    let value = pr::solve_u_quat_bisection(tmp, conservative, left, right);

    state::State::from_f64(value)
}

#[cfg(test)]
mod tests {
    use super::*;

    const EPS: f64 = 1e-10;

    fn assert_close(a: f64, b: f64) {
        assert!(
            (a - b).abs() < EPS,
            "Expected {}, got {}, error = {}",
            b,
            a,
            (a - b).abs()
        );
    }

    // ==========================================
    // Restriction tests
    // ==========================================

    #[test]
    fn test_restriction_constant() {
        let stencil: [state::State; 6] = std::array::from_fn(|_| state::State::from_f64(2.5));

        let result = restriction_1d(stencil);

        assert_close(result.u, 2.5);
    }

    #[test]
    fn test_restriction_finite() {
        let values = [1.0, 1.2, 1.5, 1.8, 2.0, 2.2];

        let stencil: [state::State; 6] = std::array::from_fn(|i| state::State::from_f64(values[i]));

        let result = restriction_1d(stencil);

        assert!(result.u.is_finite());
    }

    // ==========================================
    // Prolongation tests
    // ==========================================

    #[test]
    fn test_prolongation_constant_left() {
        let stencil: [state::State; 5] = std::array::from_fn(|_| state::State::from_f64(3.0));

        let result = prolongation_1d(stencil, pr::CellPosition::LEFT);

        assert_close(result.u, 3.0);
    }

    #[test]
    fn test_prolongation_constant_right() {
        let stencil: [state::State; 5] = std::array::from_fn(|_| state::State::from_f64(3.0));

        let result = prolongation_1d(stencil, pr::CellPosition::RIGHT);

        assert_close(result.u, 3.0);
    }

    #[test]
    fn test_prolongation_finite() {
        let values = [1.0, 1.2, 1.5, 1.8, 2.0];

        let stencil: [state::State; 5] = std::array::from_fn(|i| state::State::from_f64(values[i]));

        let left = prolongation_1d(stencil, pr::CellPosition::LEFT);

        let right = prolongation_1d(stencil, pr::CellPosition::RIGHT);

        assert!(left.u.is_finite());
        assert!(right.u.is_finite());
    }

    #[test]
    fn restriction_1d_exp_test() {
        // U(x) = exp(x)

        // Stencil coordinates:
        // [-0.75, -0.25, 0.25, 0.75, 1.25, 1.75]

        let x: [f64; 6] = [-0.75, -0.25, 0.25, 0.75, 1.25, 1.75];

        let stencil: [state::State; 6] =
            std::array::from_fn(|i| state::State::from_f64(x[i].exp()));

        let result = restriction_1d(stencil);

        // Exact solution: U(0.5)
        let exact = 0.5_f64.exp();

        let error = (result.u - exact).abs();

        println!("Restriction result = {:.12}", result.u);
        println!("Exact value        = {:.12}", exact);
        println!("Absolute error     = {:.12e}", error);

        assert!(error < 2e-1, "Restriction error too large: {}", error);
    }

    #[test]
    fn prolongation_1d_exp_test() {
        // U(x) = exp(x)

        // Original stencil coordinates:
        // [-2, -1, 0, 1, 2]

        let x: [f64; 5] = [-2.0, -1.0, 0.0, 1.0, 2.0];

        let make_stencil =
            || -> [state::State; 5] { std::array::from_fn(|i| state::State::from_f64(x[i].exp())) };

        // RIGHT: reconstruct U(0.25)
        let right = prolongation_1d(make_stencil(), pr::CellPosition::RIGHT);

        // LEFT: reconstruct U(-0.25)
        let left = prolongation_1d(make_stencil(), pr::CellPosition::LEFT);

        let exact_right = 0.25_f64.exp();
        let exact_left = (-0.25_f64).exp();

        let error_right = (right.u - exact_right).abs();
        let error_left = (left.u - exact_left).abs();

        println!("LEFT:");
        println!("Numerical = {:.12}", left.u);
        println!("Exact     = {:.12}", exact_left);
        println!("Error     = {:.12e}", error_left);

        println!("\nRIGHT:");
        println!("Numerical = {:.12}", right.u);
        println!("Exact     = {:.12}", exact_right);
        println!("Error     = {:.12e}", error_right);

        assert!(
            error_left < 2e-1,
            "LEFT prolongation error too large: {}",
            error_left
        );

        assert!(
            error_right < 2e-1,
            "RIGHT prolongation error too large: {}",
            error_right
        );
    }

    fn make_level(
        level: usize,
        nx: usize,
        dx: f64,
        value_fn: impl Fn(usize) -> f64,
        state: state::CellSate,
    ) -> Level {
        let mut result = Level::new(level, GridInfo::new(0.0, dx, nx));

        for i in 0..nx {
            result.value[i] = state::State::from_f64(value_fn(i));
            result.state[i] = state;
        }

        result
    }

    fn make_field() -> Field {
        let r = 2;

        let coarse = make_level(
            0,
            12,
            1.0,
            |i| ((i as f64) - 4.0).exp(),
            state::CellSate::ACTIVE,
        );

        let fine = make_level(
            1,
            24,
            0.5,
            |i| ((i as f64) - 8.5).exp(),
            state::CellSate::ACTIVE,
        );

        Field {
            grid_info: GridInfo::new(0.0, 1.0, 12),
            r,
            levels: vec![coarse, fine],
        }
    }

    #[test]
    fn test_prolongation_point_exp() {
        let field = make_field();

        // Fine index 8:
        // center = 8 / 2 = 4
        // position = LEFT
        let left = field.prolongation_point(1, 8);

        // Fine index 9:
        // center = 9 / 2 = 4
        // position = RIGHT
        let right = field.prolongation_point(1, 9);

        let stencil: [state::State; 5] = std::array::from_fn(|i| field.levels[0].value[i + 2]);

        let expected_left = prolongation_1d(stencil, pr::CellPosition::LEFT);

        let expected_right = prolongation_1d(stencil, pr::CellPosition::RIGHT);

        assert_close(left.u, expected_left.u);
        assert_close(right.u, expected_right.u);

        assert!(left.u.is_finite());
        assert!(right.u.is_finite());
    }

    #[test]
    fn test_restriction_point_exp() {
        let field = make_field();

        let idx = 4;
        let center = 2 * idx;

        let result = field.restriction_point(0, idx);

        let stencil: [state::State; 6] =
            std::array::from_fn(|i| field.levels[1].value[center + i - 2]);

        let expected = restriction_1d(stencil);

        assert_close(result.u, expected.u);

        assert!(result.u.is_finite());
    }

    #[test]
    fn test_label_ghost() {
        let mut field = make_field();

        // Set level 1 to EMPTY
        for s in field.levels[1].state.iter_mut() {
            *s = state::CellSate::EMPTY;
        }

        // Create two separated active patches (3 ghost layers on each side).
        field.levels[1].state[5] = state::CellSate::ACTIVE;
        field.levels[1].state[12] = state::CellSate::ACTIVE;

        field.label_ghost();

        let result = &field.levels[1].state;

        // Left interface: EMPTY | ACTIVE at cell 5.
        assert_eq!(result[2], state::CellSate::GHOST);
        assert_eq!(result[3], state::CellSate::GHOST);
        assert_eq!(result[4], state::CellSate::GHOST);

        // Right interface: ACTIVE | EMPTY at cell 5.
        assert_eq!(result[6], state::CellSate::GHOST);
        assert_eq!(result[7], state::CellSate::GHOST);
        assert_eq!(result[8], state::CellSate::GHOST);

        // Left interface: EMPTY | ACTIVE at cell 12.
        assert_eq!(result[9], state::CellSate::GHOST);
        assert_eq!(result[10], state::CellSate::GHOST);
        assert_eq!(result[11], state::CellSate::GHOST);

        // Right interface: ACTIVE | EMPTY at cell 12.
        assert_eq!(result[13], state::CellSate::GHOST);
        assert_eq!(result[14], state::CellSate::GHOST);
        assert_eq!(result[15], state::CellSate::GHOST);

        // ACTIVE cells must remain unchanged.
        assert_eq!(result[5], state::CellSate::ACTIVE);
        assert_eq!(result[12], state::CellSate::ACTIVE);

        // Other EMPTY cells must remain EMPTY.
        assert_eq!(result[0], state::CellSate::EMPTY);
        assert_eq!(result[1], state::CellSate::EMPTY);
        assert_eq!(result[16], state::CellSate::EMPTY);
    }

    #[test]
    fn test_ghost_prolongation_exp() {
        let mut field = make_field();

        let idx = 8;

        field.levels[1].state[idx] = state::CellSate::GHOST;

        let expected = field.prolongation_point(1, idx);

        field.ghost_prolongation();

        let result = field.levels[1].value[idx];

        assert_close(result.u, expected.u);
        assert!(result.u.is_finite());

        // Other cells should not be modified
        assert_eq!(field.levels[1].state[idx], state::CellSate::GHOST);
    }

    #[test]
    fn test_covered_restriction_exp() {
        let mut field = make_field();

        let idx = 4;

        field.levels[0].state[idx] = state::CellSate::COVERED;

        let expected = field.restriction_point(0, idx);

        field.covered_restriction();

        let result = field.levels[0].value[idx];

        assert_close(result.u, expected.u);
        assert!(result.u.is_finite());

        assert_eq!(field.levels[0].state[idx], state::CellSate::COVERED);
    }

    #[test]
    fn test_sync_state_exp() {
        let mut field = make_field();

        let ghost_idx = 8;
        let covered_idx = 4;

        // Set ghost cell
        field.levels[1].state[ghost_idx] = state::CellSate::GHOST;

        // Set covered cell
        field.levels[0].state[covered_idx] = state::CellSate::COVERED;

        // Manually execute the two stages
        let mut expected = make_field();

        expected.levels[1].state[ghost_idx] = state::CellSate::GHOST;

        expected.levels[0].state[covered_idx] = state::CellSate::COVERED;

        // Stage 1: Ghost prolongation
        expected.ghost_prolongation();

        let expected_ghost = expected.levels[1].value[ghost_idx];

        // Stage 2: Covered restriction
        expected.covered_restriction();

        let expected_covered = expected.levels[0].value[covered_idx];

        // Execute sync_state
        field.sync_state();

        // Check ghost
        assert_close(field.levels[1].value[ghost_idx].u, expected_ghost.u);

        // Check covered
        assert_close(field.levels[0].value[covered_idx].u, expected_covered.u);
    }
}
