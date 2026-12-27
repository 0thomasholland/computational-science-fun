use ndarray::Array2;

pub struct Wavefield {
    pub vx: Array2<f64>,
    pub vz: Array2<f64>,
    pub sigma_xx: Array2<f64>,
    pub sigma_zz: Array2<f64>,
    pub sigma_xz: Array2<f64>,
}

impl Wavefield {
    pub fn new(nx: usize, nz: usize) -> Self {
        Wavefield {
            vx: Array2::zeros((nx, nz)),
            vz: Array2::zeros((nx, nz)),
            sigma_xx: Array2::zeros((nx, nz)),
            sigma_zz: Array2::zeros((nx, nz)),
            sigma_xz: Array2::zeros((nx, nz)),
        }
    }

    pub fn zero(&mut self) {
        self.vx.fill(0.0);
        self.vz.fill(0.0);
        self.sigma_xx.fill(0.0);
        self.sigma_zz.fill(0.0);
        self.sigma_xz.fill(0.0);
    }

    /// Divergence of velocity at the (i, k) points, left at zero on the first row and column.
    pub fn compute_divergence(&self, dx: f64, dz: f64) -> Array2<f64> {
        let (nx, nz) = self.vx.dim();
        let mut div = Array2::<f64>::zeros((nx, nz));

        for i in 1..nx {
            for k in 1..nz {
                let dvx_dx = (self.vx[[i, k]] - self.vx[[i - 1, k]]) / dx;
                let dvz_dz = (self.vz[[i, k]] - self.vz[[i, k - 1]]) / dz;
                div[[i, k]] = dvx_dx + dvz_dz;
            }
        }
        div
    }

    /// Out-of-plane component of the curl of velocity, dvz/dx - dvx/dz, at the
    /// (i+1/2, k+1/2) points. Left at zero on the last row and column.
    pub fn compute_curl(&self, dx: f64, dz: f64) -> Array2<f64> {
        let (nx, nz) = self.vx.dim();
        let mut curl = Array2::<f64>::zeros((nx, nz));

        for i in 0..nx - 1 {
            for k in 0..nz - 1 {
                let dvz_dx = (self.vz[[i + 1, k]] - self.vz[[i, k]]) / dx;
                let dvx_dz = (self.vx[[i, k + 1]] - self.vx[[i, k]]) / dz;
                curl[[i, k]] = dvz_dx - dvx_dz;
            }
        }
        curl
    }

    pub fn compute_velocity_magnitude(&self) -> Array2<f64> {
        let (nx, nz) = self.vx.dim();
        let mut mag = Array2::<f64>::zeros((nx, nz));
        for i in 0..nx {
            for k in 0..nz {
                mag[[i, k]] = (self.vx[[i, k]].powi(2) + self.vz[[i, k]].powi(2)).sqrt();
            }
        }

        mag
    }
}
