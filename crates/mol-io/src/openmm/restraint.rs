//! Position restraints as OpenMM `CustomExternalForce` expressions.

/// One of the expressions the SDK writes. The reader accepts only these.
#[derive(Debug, Clone, Copy)]
pub(super) struct RestraintForm {
    pub energy: &'static str,
    /// Uses the nearest periodic image; OpenMM needs a periodic system for it.
    pub periodic: bool,
    /// One force constant for all axes.
    pub even: bool,
}

impl RestraintForm {
    pub const ALL: [Self; 4] = [
        Self {
            energy: "0.5*k*periodicdistance(x,y,z,x0,y0,z0)^2",
            periodic: true,
            even: true,
        },
        Self {
            energy: "0.5*k*((x-x0)^2+(y-y0)^2+(z-z0)^2)",
            periodic: false,
            even: true,
        },
        Self {
            energy: "0.5*(kx*periodicdistance(x,0,0,x0,0,0)^2+ky*periodicdistance(0,y,0,0,y0,0)^2+kz*periodicdistance(0,0,z,0,0,z0)^2)",
            periodic: true,
            even: false,
        },
        Self {
            energy: "0.5*(kx*(x-x0)^2+ky*(y-y0)^2+kz*(z-z0)^2)",
            periodic: false,
            even: false,
        },
    ];

    /// Names of the per-particle parameters, in order.
    pub fn parameters(&self) -> &'static [&'static str] {
        if self.even {
            &["k", "x0", "y0", "z0"]
        } else {
            &["kx", "ky", "kz", "x0", "y0", "z0"]
        }
    }
}

/// Expressions for flat-bottom restraints. `s` is 1 to keep an atom in and -1 to
/// keep it out; `ax`, `ay`, and `az` are 1 for the axes that count. The tiny
/// constant keeps the derivative finite at the center.
pub(super) struct FlatBottomForm {
    pub energy: &'static str,
    pub periodic: bool,
    pub sphere: bool,
}

impl FlatBottomForm {
    pub const ALL: [Self; 4] = [
        Self {
            energy: "0.5*k*step(s*(d-r))*(d-r)^2; d=sqrt(periodicdistance(x,y,z,x0,y0,z0)^2+1e-24)",
            periodic: true,
            sphere: true,
        },
        Self {
            energy: "0.5*k*step(s*(d-r))*(d-r)^2; d=sqrt((x-x0)^2+(y-y0)^2+(z-z0)^2+1e-24)",
            periodic: false,
            sphere: true,
        },
        Self {
            energy: "0.5*k*step(s*(d-r))*(d-r)^2; d=sqrt(ax*periodicdistance(x,0,0,x0,0,0)^2+ay*periodicdistance(0,y,0,0,y0,0)^2+az*periodicdistance(0,0,z,0,0,z0)^2+1e-24)",
            periodic: true,
            sphere: false,
        },
        Self {
            energy: "0.5*k*step(s*(d-r))*(d-r)^2; d=sqrt(ax*(x-x0)^2+ay*(y-y0)^2+az*(z-z0)^2+1e-24)",
            periodic: false,
            sphere: false,
        },
    ];

    pub fn parameters(&self) -> &'static [&'static str] {
        if self.sphere {
            &["k", "r", "s", "x0", "y0", "z0"]
        } else {
            &["k", "r", "s", "ax", "ay", "az", "x0", "y0", "z0"]
        }
    }
}
