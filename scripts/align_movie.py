# align_movie.py
# Run with: chimerax --nogui --script align_movie.py

from chimerax.core.commands import run
from chimerax.geometry import Place
import numpy as np
import os

# ---------------- SETTINGS ----------------
FILE_A = "bindcraft-1.pdb"     # stays fixed (reference)
FILE_B = "bindcraft-2.pdb"     # this one moves/aligns
N_FRAMES = 60
OUT_DIR = "frames"
IMG_W, IMG_H = 900, 700

# artificial starting offset applied to the moving protein
START_TURN_Y = 60
START_TURN_X = 30
START_MOVE_X = 25
# -------------------------------------------

os.makedirs(OUT_DIR, exist_ok=True)

# ---- load ----
run(session, f"open {FILE_A}")
run(session, f"open {FILE_B}")

ref_model = session.models[0]   # #1
mov_model = session.models[1]   # #2

run(session, "hide atoms")
run(session, "show cartoon")
run(session, "color #1 cyan")
run(session, "color #2 orange")
run(session, "background solid white")
run(session, "lighting soft")

# ---- give it a starting offset so there's something to animate ----
run(session, f"turn y {START_TURN_Y} model #2")
run(session, f"turn x {START_TURN_X} model #2")
run(session, f"move x {START_MOVE_X} model #2")
run(session, "view")

start_place = mov_model.position   # Place object, transform BEFORE alignment

# ---- Kabsch alignment via ChimeraX; this moves #2 onto #1 ----
# If sequences/numbering differ, uncomment the matchmaker line first:
# run(session, "matchmaker #2 to #1")
run(session, "align #2 to #1")

end_place = mov_model.position     # Place object, transform AFTER alignment

# reset to start so we can animate forward
mov_model.position = start_place

# ---- convert Place -> 3x3 rotation + translation ----
def place_to_R_t(place):
    m = np.array(place.matrix)   # 3x4: [R | t]
    R = m[:, :3]
    t = m[:, 3]
    return R, t

def R_to_quaternion(R):
    # standard rotation-matrix -> quaternion (w, x, y, z)
    tr = np.trace(R)
    if tr > 0:
        S = np.sqrt(tr + 1.0) * 2
        w = 0.25 * S
        x = (R[2, 1] - R[1, 2]) / S
        y = (R[0, 2] - R[2, 0]) / S
        z = (R[1, 0] - R[0, 1]) / S
    elif R[0, 0] > R[1, 1] and R[0, 0] > R[2, 2]:
        S = np.sqrt(1.0 + R[0, 0] - R[1, 1] - R[2, 2]) * 2
        w = (R[2, 1] - R[1, 2]) / S
        x = 0.25 * S
        y = (R[0, 1] + R[1, 0]) / S
        z = (R[0, 2] + R[2, 0]) / S
    elif R[1, 1] > R[2, 2]:
        S = np.sqrt(1.0 + R[1, 1] - R[0, 0] - R[2, 2]) * 2
        w = (R[0, 2] - R[2, 0]) / S
        x = (R[0, 1] + R[1, 0]) / S
        y = 0.25 * S
        z = (R[1, 2] + R[2, 1]) / S
    else:
        S = np.sqrt(1.0 + R[2, 2] - R[0, 0] - R[1, 1]) * 2
        w = (R[1, 0] - R[0, 1]) / S
        x = (R[0, 2] + R[2, 0]) / S
        y = (R[1, 2] + R[2, 1]) / S
        z = 0.25 * S
    q = np.array([w, x, y, z])
    return q / np.linalg.norm(q)

def quaternion_to_R(q):
    w, x, y, z = q
    return np.array([
        [1 - 2*(y*y + z*z), 2*(x*y - z*w),     2*(x*z + y*w)],
        [2*(x*y + z*w),     1 - 2*(x*x + z*z), 2*(y*z - x*w)],
        [2*(x*z - y*w),     2*(y*z + x*w),     1 - 2*(x*x + y*y)]
    ])

def slerp(q0, q1, t):
    dot = np.dot(q0, q1)
    if dot < 0:
        q1 = -q1
        dot = -dot
    if dot > 0.9995:
        result = q0 + t * (q1 - q0)
        return result / np.linalg.norm(result)
    theta0 = np.arccos(np.clip(dot, -1, 1))
    theta = theta0 * t
    q2 = q1 - q0 * dot
    q2 = q2 / np.linalg.norm(q2)
    return q0 * np.cos(theta) + q2 * np.sin(theta)

R_start, t_start = place_to_R_t(start_place)
R_end, t_end = place_to_R_t(end_place)
q_start = R_to_quaternion(R_start)
q_end = R_to_quaternion(R_end)

# ---- render each interpolated frame ----
for i in range(N_FRAMES):
    t = i / (N_FRAMES - 1)
    q = slerp(q_start, q_end, t)
    R = quaternion_to_R(q)
    trans = (1 - t) * t_start + t * t_end

    matrix_3x4 = np.zeros((3, 4))
    matrix_3x4[:, :3] = R
    matrix_3x4[:, 3] = trans

    mov_model.position = Place(matrix=matrix_3x4)

    run(session, f"save {OUT_DIR}/frame{i:03d}.png width {IMG_W} height {IMG_H} supersample 3")
    print(f"saved frame {i+1}/{N_FRAMES}")

# ---- final RMSD, printed to the log ----
run(session, "align #2 to #1")

run(session, "exit")