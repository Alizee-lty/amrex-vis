import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "src"
sys.path.insert(0, str(SRC))

from io_euler import export_euler_rays


def main():
    euler_path = "/data2/lty/202512-MovingBD/Jorg_Apex-Lag/euler/isotparp_rp-re-rp/G-Fbased-changedBD"
    output_path = None
    variables = ("p", "rho", "u")
    ray_axis = 0
    ray_coords = None
    frame_stride = 1
    overwrite = True

    export_euler_rays(
        euler_path=euler_path,
        output_path=output_path,
        variables=variables,
        ray_axis=ray_axis,
        ray_coords=ray_coords,
        frame_stride=frame_stride,
        overwrite=overwrite,
    )


if __name__ == "__main__":
    main()
