import trimesh
import numpy as np
import sys
sys.stdout.reconfigure(encoding='utf-8')


def calculate_helical_plate_angles(stl_file_path, helix_pitch_mm, displacement_mm=10.0):
    """
    Analyzes an STL file of a helical plate to find horizontal, vertical, and normal angles
    after a specified axial displacement.
    """
    try:
        mesh = trimesh.load(stl_file_path)

        #mesh = trimesh.load("C:\\Users\\saten\\Downloads\\meshmixtuer\\acetabular_fracture.stl")
        if not isinstance(mesh, trimesh.Trimesh):
            print("Error: STL file could not be loaded as a mesh.")
            return None, None, None

        # Step 1: Identify a suitable face (with min Y and a normal not aligned to Z)
        min_y = float('inf')
        ref_face_index = None

        for i, face in enumerate(mesh.faces):
            vertices = mesh.vertices[face]
            centroid = vertices.mean(axis=0)
            normal = mesh.face_normals[i]

            if centroid[1] < min_y and abs(normal[2]) < 0.8:
                min_y = centroid[1]
                ref_face_index = i

        if ref_face_index is None:
            print("Error: No suitable reference face found.")
            return None, None, None

        normal = mesh.face_normals[ref_face_index]
        face = mesh.faces[ref_face_index]
        centroid = mesh.vertices[face].mean(axis=0)

        # Step 2: Define initial vectors
        normal = normal / np.linalg.norm(normal)
        proj_xy = normal[:2]

        if np.linalg.norm(proj_xy) < 1e-6:
            horizontal = np.array([1.0, 0.0, 0.0])
        else:
            horizontal = np.array([-proj_xy[1], proj_xy[0], 0.0])
            horizontal /= np.linalg.norm(horizontal)

        vertical = np.cross(normal, horizontal)
        vertical /= np.linalg.norm(vertical)

        # Step 3: Apply helical transformation
        if helix_pitch_mm == 0:
            print("Error: Helix pitch cannot be zero.")
            return None, None, None

        theta = (displacement_mm / helix_pitch_mm) * 2 * np.pi
        cos_t = np.cos(theta)
        sin_t = np.sin(theta)
        rotation_matrix = np.array([
            [cos_t, -sin_t, 0],
            [sin_t,  cos_t, 0],
            [0,      0,     1]
        ])

        # Step 4: Rotate vectors
        h_final = rotation_matrix @ horizontal
        v_final = rotation_matrix @ vertical
        n_final = rotation_matrix @ normal

        # Step 5: Calculate angles
        def angle_between(v1, v2):
            dot = np.clip(np.dot(v1, v2), -1.0, 1.0)
            return np.degrees(np.arccos(dot))

        alpha = angle_between(horizontal, h_final)
        beta = angle_between(vertical, v_final)
        gamma = angle_between(normal, n_final)

        return alpha, beta, gamma

    except Exception as e:
        print(f"Exception: {e}")
        return None, None, None


if __name__ == "__main__":
    # Define parameters
    stl_file = 'helical_plate.stl'
    helix_pitch_mm = 100.0

    # Optional: generate dummy STL file
    try:
        points = []
        faces = []
        segments = 10
        width = 10
        height = 1

        for i in range(segments + 1):
            z = (i / segments) * helix_pitch_mm
            angle = (i / segments) * 2 * np.pi
            cos_a = np.cos(angle)
            sin_a = np.sin(angle)

            # Four corner points of a rectangle
            for dx, dy in [(+width/2, +height/2), (-width/2, +height/2),
                           (-width/2, -height/2), (+width/2, -height/2)]:
                x = dx * cos_a - dy * sin_a
                y = dx * sin_a + dy * cos_a
                points.append([x, y, z])

            if i > 0:
                pi = (i - 1) * 4
                ci = i * 4
                # Connect previous and current segment with quads
                faces += [
                    [pi,     ci,     ci+1], [pi,     ci+1, pi+1],
                    [pi+1,   ci+1,   ci+2], [pi+1,   ci+2, pi+2],
                    [pi+2,   ci+2,   ci+3], [pi+2,   ci+3, pi+3],
                    [pi+3,   ci+3,   ci],   [pi+3,   ci,   pi]
                ]

        dummy_mesh = trimesh.Trimesh(vertices=np.array(points), faces=np.array(faces))
        dummy_mesh.export(stl_file)
        print(f"Dummy STL created: {stl_file}")

    except Exception as e:
        print(f"Could not create dummy STL: {e}")

    #  NEW: Table for angle changes from 10mm to 100mm 
    print("\nAngle changes every 10mm for 100mm long helical plate:")
    #print(f"{'Displacement (mm)':<20}{'Alpha (°)':<15}{'Beta (°)':<15}{'Gamma (°)':<15}")
    print(f"{'Displacement (mm)':<20}{'Alpha (deg)':<15}{'Beta (deg)':<15}{'Gamma (deg)':<15}")

   # print(f"{'Displacement (mm)':<20}{'Alpha':<15}{'Beta':<15}{'Gamma':<15}")

    print("-" * 65)

    for d in range(10, 101, 10):
        alpha, beta, gamma = calculate_helical_plate_angles(stl_file, helix_pitch_mm, displacement_mm=d)
        if all(a is not None for a in [alpha, beta, gamma]):
            print(f"{d:<20}{alpha:<15.2f}{beta:<15.2f}{gamma:<15.2f}")
        else:
            print(f"{d:<20}{'Error':<15}{'Error':<15}{'Error':<15}")
            #print(f"{'Displacement (mm)':<20}{'Alpha':<15}{'Beta':<15}{'Gamma':<15}")

