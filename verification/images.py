"""Compare the decoded daily state plot in the two supplied local source PDFs."""
import sys
from pypdf import PdfReader
from hashlib import sha256

if __name__=='__main__':
    first,second = (PdfReader(p) for p in sys.argv[1:])
    assert (len(first.pages),len(second.pages))==(64,8)
    def raster(pdf,i):
        rgb=pdf.pages[i-1].images[0].image.convert("RGB")
        assert rgb.size==(2048,1479)
        return rgb.tobytes()
    a,b=raster(first,57),raster(second,1)
    assert a==b
    print('PASS equal decoded S1 images',sha256(a).hexdigest())
