function show(divID) {
  var item = document.getElementById(divID);
  if (item) {
    item.className='unhidden';
  }
}
function hide(divID) {
  var item = document.getElementById(divID);
  if (item) {
    item.className='hidden';
  }
}
function showhide(divID) {
  var item = document.getElementById(divID);
  if (item) {
    item.className=(item.className=='hidden')?'unhidden':'hidden';
  }
}
function toggle_pile_visibility(divID) {
  var item = document.getElementById(divID);
  if (item) {
    item.className=(item.className=='pile_unvisible')?'pile_visible':'pile_unvisible';
  }
}
function pile_visible(divID) {
  var item = document.getElementById(divID);
  if (item) {
    item.className='pile_visible';
  }
}
function pile_unvisible(divID) {
  var item = document.getElementById(divID);
  if (item) {
    item.className='pile_unvisible';
  }
}
