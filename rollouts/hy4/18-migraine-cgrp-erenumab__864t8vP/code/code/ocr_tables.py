from rapidocr_onnxruntime import RapidOCR
import sys, json
ocr=RapidOCR()
for f in sys.argv[1:]:
    res,elapse=ocr('/app/analysis/data/'+f)
    print('===',f,'n boxes',len(res) if res else 0)
    if res:
        for box,txt,score in res:
            print(round(box[0][0]),round(box[0][1]),repr(txt),round(score,2))
