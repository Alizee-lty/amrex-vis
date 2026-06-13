from dataclasses import dataclass
from pathlib import Path


@dataclass
class CaseConfig:
    euler_path: str
    lag_path: str | None = None
    output_root: str = "analysis_output"
    x_scale: float = 1.0
    time_tolerance: float = 1e-5
    frame_stride: int = 5
    var_names: tuple[str, ...] = ("p", "rho", "u")

    @property
    def euler_h5_path(self) -> str:
        return str(Path(self.euler_path) / "amrex_rays.h5")
