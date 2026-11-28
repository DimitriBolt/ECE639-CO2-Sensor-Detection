"""Build a standalone offline player from the compiled Beamer PDF and three MP4 files."""
import base64
import json
from pathlib import Path
import subprocess
import tempfile

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
PDF = HERE / "ECE639_CO2_Detection.pdf"
CLIPS = {
    6: ("Moving window across the 2021 transition", ROOT/"output/ece639_co2/animations/moving_window_1006.mp4"),
    11: ("Reducing variability at a fixed mean", ROOT/"stage03/animations/variability_reduction.mp4"),
    12: ("A fixed Gaussian LRT on historical sensor 1006", ROOT/"output/ece639_co2/animations/stage02/moving_window_lrt_1006.mp4"),
}
def data_uri(path, mime):
    return "data:"+mime+";base64,"+base64.b64encode(path.read_bytes()).decode("ascii")
def main():
    with tempfile.TemporaryDirectory() as temp:
        prefix=Path(temp)/"slide"
        subprocess.run(["pdftoppm","-scale-to","1450","-jpeg","-jpegopt","quality=88",
                        str(PDF),str(prefix)],check=True)
        files=sorted(Path(temp).glob("slide-*.jpg"))
        if len(files)!=17: raise ValueError("Expected 13 main slides plus 4 appendices; update the player map.")
        pages=[data_uri(p,"image/jpeg") for p in files]
    clips={n:{"title":title,"video":data_uri(p,"video/mp4")} for n,(title,p) in CLIPS.items()}
    template=(HERE/"player_template.html").read_text()
    html=template.replace("/* SLIDE_DATA */ null",json.dumps(pages)).replace("/* CLIP_DATA */ null",json.dumps(clips))
    (HERE/"play.html").write_text(html)
if __name__=="__main__":main()
