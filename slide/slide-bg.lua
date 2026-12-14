-- 모든 슬라이드(## 헤더)에 reveal 기본 배경 속성을 넣는다.
-- JS 로 나중에 덧입히면 PDF/PPT 변환 시 배경이 빠지므로 data-background-* 로 직접 지정.
-- background-color 가 지정된 섹션 구분 슬라이드(진초록)는 제외.
function Header(el)
  if el.level == 2 and not el.attributes["background-color"] and not el.attributes["background-image"] then
    el.attributes["background-image"] = "bg_slide.png"
    el.attributes["background-size"] = "cover"
    el.attributes["background-opacity"] = "0.12"
  end
  return el
end
